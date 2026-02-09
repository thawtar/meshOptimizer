/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2025 Splash Innovations
-------------------------------------------------------------------------------
License
    This file is part of meshOptimizer.

\*---------------------------------------------------------------------------*/

#include "constraintManager.H"
#include "emptyPolyPatch.H"
#include "labelledTri.H"
#include "pointIndexHit.H"
#include "mathematicalConstants.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

constraintManager::constraintManager
(
    const polyMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    featureAngleCos_
    (
        Foam::cos
        (
            dict.getOrDefault<scalar>("featureAngle", 30)
          * constant::mathematical::pi / 180.0
        )
    ),
    pointType_(mesh.nPoints(), INTERIOR),
    surfaceNormal_(mesh.nPoints(), vector(Zero)),
    edgeDirection_(mesh.nPoints(), vector(Zero)),
    originalPoints_(mesh.points()),
    pointSearchIndex_(mesh.nPoints(), -1)
{
    classifyPoints(dict);
    buildSurfaceSearches();
}


constraintManager::~constraintManager()
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void constraintManager::classifyPoints(const dictionary& dict)
{
    const polyBoundaryMesh& bm = mesh_.boundaryMesh();
    const pointField& points = mesh_.points();
    const faceList& faces = mesh_.faces();
    const label nInternalFaces = mesh_.nInternalFaces();

    // ------------------------------------------------------------------
    // Step 1: Determine per-patch constraint mode
    //   -1 = skip (empty patch)
    //   BOUNDARY_SLIDE = slide (default for non-empty)
    //   FIXED = frozen
    // ------------------------------------------------------------------

    labelList patchMode(bm.size(), BOUNDARY_SLIDE);

    forAll(bm, patchI)
    {
        if (isA<emptyPolyPatch>(bm[patchI]))
        {
            patchMode[patchI] = -1;
            continue;
        }

        if (dict.found("patches"))
        {
            const dictionary& patchesDict = dict.subDict("patches");
            if (patchesDict.found(bm[patchI].name()))
            {
                const dictionary& pd =
                    patchesDict.subDict(bm[patchI].name());
                const word typeStr = pd.get<word>("type");

                if (typeStr == "fixed")
                {
                    patchMode[patchI] = FIXED;
                }
                // else default: BOUNDARY_SLIDE
            }
        }
    }

    // ------------------------------------------------------------------
    // Step 2: Mark each point with initial type from patches
    //   FIXED wins over BOUNDARY_SLIDE wins over INTERIOR
    // ------------------------------------------------------------------

    forAll(bm, patchI)
    {
        if (patchMode[patchI] < 0) continue;

        const polyPatch& pp = bm[patchI];
        const labelList& meshPts = pp.meshPoints();

        forAll(meshPts, i)
        {
            const label ptI = meshPts[i];

            if (patchMode[patchI] == FIXED)
            {
                pointType_[ptI] = FIXED;
            }
            else if (pointType_[ptI] == INTERIOR)
            {
                pointType_[ptI] = BOUNDARY_SLIDE;
            }
        }
    }

    // ------------------------------------------------------------------
    // Step 3: Feature edge detection among BOUNDARY_SLIDE points
    // ------------------------------------------------------------------

    const labelListList& pointFaces = mesh_.pointFaces();

    // Per-point: count of feature edges and neighbor endpoints
    labelList nFeatureEdges(mesh_.nPoints(), 0);
    List<DynamicList<label>> featureNeighbors(mesh_.nPoints());

    for (label ptI = 0; ptI < mesh_.nPoints(); ++ptI)
    {
        if (pointType_[ptI] != BOUNDARY_SLIDE) continue;

        // Collect relevant boundary faces (non-empty, non-fixed)
        const labelList& pFaces = pointFaces[ptI];
        DynamicList<label> bndFaces;

        for (const label fI : pFaces)
        {
            if (fI < nInternalFaces) continue;

            const label patchI = bm.whichPatch(fI);
            if (patchI < 0) continue;
            if (patchMode[patchI] < 0) continue;   // empty
            if (patchMode[patchI] == FIXED) continue;

            bndFaces.append(fI);
        }

        if (bndFaces.size() < 2) continue;

        // For each pair, find shared edges through ptI and check angle
        labelHashSet countedNeighbors;

        for (label i = 0; i < bndFaces.size(); ++i)
        {
            const face& f1 = faces[bndFaces[i]];

            for (label j = i + 1; j < bndFaces.size(); ++j)
            {
                const face& f2 = faces[bndFaces[j]];

                // Find points shared by f1 and f2 (other than ptI)
                forAll(f1, k)
                {
                    const label candidate = f1[k];
                    if (candidate == ptI) continue;

                    // Check if f2 contains this point
                    bool inF2 = false;
                    forAll(f2, l)
                    {
                        if (f2[l] == candidate)
                        {
                            inF2 = true;
                            break;
                        }
                    }

                    if (inF2 && !countedNeighbors.found(candidate))
                    {
                        countedNeighbors.insert(candidate);

                        // Edge ptI--candidate shared by f1 and f2
                        vector n1 = f1.areaNormal(points);
                        vector n2 = f2.areaNormal(points);
                        const scalar mag1 = mag(n1);
                        const scalar mag2 = mag(n2);

                        if (mag1 > SMALL && mag2 > SMALL)
                        {
                            n1 /= mag1;
                            n2 /= mag2;

                            if ((n1 & n2) < featureAngleCos_)
                            {
                                nFeatureEdges[ptI]++;
                                featureNeighbors[ptI].append(candidate);
                            }
                        }
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------
    // Step 4: Upgrade BOUNDARY_SLIDE based on feature edge count
    //   1-2 feature edges → FEATURE_EDGE
    //   >2 feature edges → FEATURE_POINT
    // ------------------------------------------------------------------

    for (label ptI = 0; ptI < mesh_.nPoints(); ++ptI)
    {
        if (pointType_[ptI] != BOUNDARY_SLIDE) continue;

        const label nFE = nFeatureEdges[ptI];

        if (nFE > 2)
        {
            pointType_[ptI] = FEATURE_POINT;
        }
        else if (nFE >= 1)
        {
            pointType_[ptI] = FEATURE_EDGE;

            const DynamicList<label>& nbrs = featureNeighbors[ptI];

            if (nbrs.size() == 1)
            {
                vector e = points[nbrs[0]] - points[ptI];
                const scalar magE = mag(e);
                if (magE > SMALL) edgeDirection_[ptI] = e / magE;
            }
            else if (nbrs.size() >= 2)
            {
                vector e = points[nbrs[1]] - points[nbrs[0]];
                const scalar magE = mag(e);
                if (magE > SMALL) edgeDirection_[ptI] = e / magE;
            }
        }
    }

    // ------------------------------------------------------------------
    // Step 5: Compute surface normals for BOUNDARY_SLIDE points
    //   Area-weighted average of surrounding non-empty boundary faces
    // ------------------------------------------------------------------

    for (label ptI = 0; ptI < mesh_.nPoints(); ++ptI)
    {
        if (pointType_[ptI] != BOUNDARY_SLIDE) continue;

        vector normalSum(Zero);
        const labelList& pFaces = pointFaces[ptI];

        for (const label fI : pFaces)
        {
            if (fI < nInternalFaces) continue;

            const label patchI = bm.whichPatch(fI);
            if (patchI < 0) continue;
            if (patchMode[patchI] < 0) continue;
            if (patchMode[patchI] == FIXED) continue;

            normalSum += faces[fI].areaNormal(points);
        }

        const scalar magN = mag(normalSum);
        if (magN > SMALL)
        {
            surfaceNormal_[ptI] = normalSum / magN;
        }
    }
}


void constraintManager::buildSurfaceSearches()
{
    const polyBoundaryMesh& bm = mesh_.boundaryMesh();

    // Find patches that have BOUNDARY_SLIDE points
    DynamicList<label> slidePatches;

    forAll(bm, patchI)
    {
        if (isA<emptyPolyPatch>(bm[patchI])) continue;

        const labelList& meshPts = bm[patchI].meshPoints();
        bool hasSlide = false;

        forAll(meshPts, i)
        {
            if (pointType_[meshPts[i]] == BOUNDARY_SLIDE)
            {
                hasSlide = true;
                break;
            }
        }

        if (hasSlide)
        {
            slidePatches.append(patchI);
        }
    }

    if (slidePatches.empty()) return;

    patchSurfaces_.resize(slidePatches.size());
    patchSearches_.resize(slidePatches.size());

    forAll(slidePatches, si)
    {
        const label patchI = slidePatches[si];
        const polyPatch& pp = bm[patchI];

        // Triangulate patch faces using patch-local coordinates
        const pointField& localPts = pp.localPoints();
        const faceList& localFaces = pp.localFaces();

        // Count triangles
        label nTris = 0;
        forAll(localFaces, faceI)
        {
            nTris += localFaces[faceI].size() - 2;
        }

        List<labelledTri> tris(nTris);
        label triI = 0;

        forAll(localFaces, faceI)
        {
            const face& f = localFaces[faceI];
            for (label i = 1; i < f.size() - 1; ++i)
            {
                tris[triI++] = labelledTri(f[0], f[i], f[i + 1], 0);
            }
        }

        patchSurfaces_.set(si, new triSurface(tris, localPts));
        patchSearches_.set(si, new triSurfaceSearch(patchSurfaces_[si]));

        // Assign BOUNDARY_SLIDE points on this patch to this search
        const labelList& meshPts = pp.meshPoints();
        forAll(meshPts, i)
        {
            const label ptI = meshPts[i];
            if (pointType_[ptI] == BOUNDARY_SLIDE)
            {
                pointSearchIndex_[ptI] = si;
            }
        }
    }
}


void constraintManager::projectVector(vector& v, const label ptI) const
{
    switch (pointType_[ptI])
    {
        case INTERIOR:
            break;

        case BOUNDARY_SLIDE:
        {
            const vector& n = surfaceNormal_[ptI];
            v -= (v & n) * n;
            break;
        }

        case FEATURE_EDGE:
        {
            const vector& e = edgeDirection_[ptI];
            v = (v & e) * e;
            break;
        }

        case FEATURE_POINT:
        case FIXED:
            v = vector(Zero);
            break;
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void constraintManager::projectGradient(vectorField& g) const
{
    forAll(g, ptI)
    {
        projectVector(g[ptI], ptI);
    }
}


void constraintManager::projectDirection(vectorField& d) const
{
    forAll(d, ptI)
    {
        projectVector(d[ptI], ptI);
    }
}


void constraintManager::projectPoints(pointField& points) const
{
    for (label ptI = 0; ptI < points.size(); ++ptI)
    {
        switch (pointType_[ptI])
        {
            case INTERIOR:
                break;

            case BOUNDARY_SLIDE:
            {
                const label si = pointSearchIndex_[ptI];
                if (si >= 0 && patchSearches_.set(si))
                {
                    pointField sample(1, points[ptI]);
                    scalarField nearDist(1, GREAT);
                    List<pointIndexHit> info(1);

                    patchSearches_[si].findNearest
                    (
                        sample,
                        nearDist,
                        info
                    );

                    if (info[0].hit())
                    {
                        points[ptI] = info[0].hitPoint();
                    }
                }
                else
                {
                    // Fallback: tangent-plane projection
                    const vector& n = surfaceNormal_[ptI];
                    const vector delta =
                        points[ptI] - originalPoints_[ptI];
                    points[ptI] =
                        originalPoints_[ptI] + delta - (delta & n) * n;
                }
                break;
            }

            case FEATURE_EDGE:
            {
                const vector& e = edgeDirection_[ptI];
                const vector delta =
                    points[ptI] - originalPoints_[ptI];
                points[ptI] = originalPoints_[ptI] + (delta & e) * e;
                break;
            }

            case FEATURE_POINT:
            case FIXED:
                points[ptI] = originalPoints_[ptI];
                break;
        }
    }
}


label constraintManager::countType(constraintType t) const
{
    label count = 0;
    forAll(pointType_, ptI)
    {
        if (pointType_[ptI] == label(t))
        {
            count++;
        }
    }
    return count;
}


void constraintManager::report() const
{
    Info<< "\nConstraint Manager Classification:" << nl
        << "  Interior:       " << countType(INTERIOR) << nl
        << "  Boundary slide: " << countType(BOUNDARY_SLIDE) << nl
        << "  Feature edge:   " << countType(FEATURE_EDGE) << nl
        << "  Feature point:  " << countType(FEATURE_POINT) << nl
        << "  Fixed:          " << countType(FIXED) << endl;
}

}
// ************************************************************************* //
