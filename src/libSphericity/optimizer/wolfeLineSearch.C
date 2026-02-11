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

#include "wolfeLineSearch.H"
#include "cellGeometry.H"
#include "faceGeometry.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

wolfeLineSearch::wolfeLineSearch
(
    const polyMesh& mesh,
    const compositeObjective& objective,
    const vectorField& directionMask,
    const scalarField& pointWeight,
    scalar c1,
    scalar c2,
    label maxIter
)
:
    mesh_(mesh),
    objective_(objective),
    directionMask_(directionMask),
    pointWeight_(pointWeight),
    c1_(c1),
    c2_(c2),
    maxIter_(maxIter)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void wolfeLineSearch::evaluate
(
    const pointField& points,
    scalar& f,
    vectorField& g
) const
{
    // f = -meanSphericity (minimization form, already globally reduced)
    f = -objective_.meanSphericity(points);

    // Paper gradient: G_P = (1/M) * sum(dSph_i/dP) per point (Eq. 2)
    // Already globally correct after sync in sphericityObjective::gradient
    const vectorField paperGrad = objective_.gradient(points);

    // Convert to true gradient of f = -meanSph:
    //   g[k] = -paperGrad[k] * M_k / nCells
    // Need global nCells and global M per point
    const label nPoints = mesh_.nPoints();
    const labelListList& pointCells = mesh_.pointCells();

    label globalNCells = mesh_.nCells();
    Foam::reduce(globalNCells, sumOp<label>());

    // Build global M per point (local M + sync)
    labelList globalM(nPoints, 0);
    for (label k = 0; k < nPoints; ++k)
    {
        globalM[k] = pointCells[k].size();
    }
    syncTools::syncPointList
    (
        mesh_, globalM, plusEqOp<label>(), label(0)
    );

    for (label k = 0; k < nPoints; ++k)
    {
        g[k] = -paperGrad[k] * scalar(globalM[k]) / scalar(globalNCells);

        // Apply direction mask (freeze empty-patch direction)
        g[k] = cmptMultiply(g[k], directionMask_[k]);
    }
}


label wolfeLineSearch::countNegativeVolumes(const pointField& points) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    // Pre-compute all face centres once
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, faces, mesh_.nFaces()
    );

    label count = 0;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        const scalar V = cellGeometry::cellVolume
        (
            points, cells[cellI], faces, faceOwner, cellI,
            faceCentres
        );
        if (V <= 0)
        {
            ++count;
        }
    }
    Foam::reduce(count, sumOp<label>());
    return count;
}


label wolfeLineSearch::countNegativePyramids(const pointField& points) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();

    label count = 0;

    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        const cell& c = cells[cellI];

        // Cell centre = average of face centres
        point cc(Zero);
        forAll(c, fi)
        {
            cc += faces[c[fi]].centre(points);
        }
        cc /= scalar(c.size());

        // Check each face pyramid: (faceCentre - cellCentre) & areaNormal > 0
        forAll(c, fi)
        {
            const face& f = faces[c[fi]];
            const point fc = f.centre(points);
            const vector an = f.areaNormal(points);

            // For owner cells, normal points outward
            // For neighbour cells, normal points inward (flip sign)
            scalar sign = 1.0;
            if (c[fi] < mesh_.nInternalFaces())
            {
                if (mesh_.faceNeighbour()[c[fi]] == cellI)
                {
                    sign = -1.0;
                }
            }

            const scalar pyr = sign * ((fc - cc) & an);
            if (pyr <= 0)
            {
                ++count;
            }
        }
    }
    Foam::reduce(count, sumOp<label>());
    return count;
}


scalar wolfeLineSearch::search
(
    const pointField& x,
    const vectorField& d,
    scalar f0,
    const vectorField& g0,
    scalar& fAlpha,
    vectorField& gAlpha,
    scalar maxAlpha
) const
{
    // Directional derivative at alpha=0 (weighted for shared points)
    const scalar dg0 = vDot(g0, d, pointWeight_);

    // Not a descent direction
    if (dg0 >= 0)
    {
        return 0;
    }

    // Count initial bad volumes and pyramids so we only reject steps that make it worse
    const label initialBadVolumes = countNegativeVolumes(x);
    const label initialBadPyramids = countNegativePyramids(x);

    scalar alphaLo = 0;
    scalar alphaHi = -1;  // negative = not yet set
    scalar alpha = min(scalar(1.0), maxAlpha);  // Capped initial step

    // Track best step satisfying Armijo (fallback if curvature not met)
    scalar bestAlpha = 0;
    scalar bestF = f0;

    for (label iter = 0; iter < maxIter_; ++iter)
    {
        pointField xTrial(x + alpha * d);

        bool shrinkUpper = false;

        if
        (
            countNegativeVolumes(xTrial) > initialBadVolumes
         || countNegativePyramids(xTrial) > initialBadPyramids
        )
        {
            // Negative volumes or inverted pyramids: must use smaller step
            shrinkUpper = true;
        }
        else
        {
            evaluate(xTrial, fAlpha, gAlpha);
            const scalar dgAlpha = vDot(gAlpha, d, pointWeight_);
            const bool armijo = (fAlpha <= f0 + c1_ * alpha * dg0);

            // Track best Armijo-satisfying step
            if (armijo && fAlpha < bestF)
            {
                bestAlpha = alpha;
                bestF = fAlpha;
            }

            if (!armijo)
            {
                // Armijo violated: need smaller step
                shrinkUpper = true;
            }
            else if (mag(dgAlpha) <= -c2_ * dg0)
            {
                // Both Wolfe conditions satisfied
                return alpha;
            }
            else if (dgAlpha >= 0)
            {
                // Overshot: minimum is between alphaLo and alpha
                shrinkUpper = true;
            }
            else
            {
                // Armijo OK, slope still negative: need larger step
                alphaLo = alpha;
            }
        }

        if (shrinkUpper)
        {
            alphaHi = alpha;
        }

        // Compute next trial alpha
        if (alphaHi > 0)
        {
            // Bisect the bracket
            alpha = 0.5 * (alphaLo + alphaHi);

            if ((alphaHi - alphaLo) < 1e-14)
            {
                break;
            }
        }
        else
        {
            // No upper bracket yet: expand
            alpha = min(2.0 * alpha, maxAlpha);
        }
    }

    // Fallback: accept best Armijo step if found
    if (bestAlpha > 0)
    {
        pointField xBest(x + bestAlpha * d);
        evaluate(xBest, fAlpha, gAlpha);
        return bestAlpha;
    }

    return 0;
}


scalar wolfeLineSearch::vDot
(
    const vectorField& a,
    const vectorField& b,
    const scalarField& pointWeight
)
{
    scalar result = 0;
    if (pointWeight.size() > 0)
    {
        forAll(a, i)
        {
            result += pointWeight[i] * (a[i] & b[i]);
        }
    }
    else
    {
        forAll(a, i)
        {
            result += a[i] & b[i];
        }
    }
    Foam::reduce(result, sumOp<scalar>());
    return result;
}

}
// ************************************************************************* //
