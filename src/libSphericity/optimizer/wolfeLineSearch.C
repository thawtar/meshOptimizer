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

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

wolfeLineSearch::wolfeLineSearch
(
    const polyMesh& mesh,
    const sphericityObjective& objective,
    const vectorField& directionMask,
    scalar c1,
    scalar c2,
    label maxIter
)
:
    mesh_(mesh),
    objective_(objective),
    directionMask_(directionMask),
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
    // f = -meanSphericity (minimization form)
    f = -objective_.meanSphericity(points);

    // Paper gradient: G_P = (1/M) * sum(dSph_i/dP) per point (Eq. 2)
    const vectorField paperGrad = objective_.gradient(points);

    // Convert to true gradient of f = -meanSph:
    //   g[k] = -paperGrad[k] * M_k / nCells
    // Since paperGrad[k] = (1/M_k)*sum(dSph_i/dP_k),
    //   g[k] = -(1/nCells)*sum(dSph_i/dP_k) = d(-meanSph)/dP_k
    const label nPoints = mesh_.nPoints();
    const labelListList& pointCells = mesh_.pointCells();
    const label nCells = mesh_.nCells();
    for (label k = 0; k < nPoints; ++k)
    {
        const label M = pointCells[k].size();
        g[k] = -paperGrad[k] * scalar(M) / scalar(nCells);

        // Apply direction mask (freeze empty-patch direction)
        g[k] = cmptMultiply(g[k], directionMask_[k]);
    }
}


bool wolfeLineSearch::allVolumesPositive(const pointField& points) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();

    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        const scalar V = cellGeometry::cellVolume
        (
            points, cells[cellI], faces
        );
        if (V <= 0)
        {
            return false;
        }
    }
    return true;
}


scalar wolfeLineSearch::search
(
    const pointField& x,
    const vectorField& d,
    scalar f0,
    const vectorField& g0,
    scalar& fAlpha,
    vectorField& gAlpha
) const
{
    // Directional derivative at alpha=0
    const scalar dg0 = vDot(g0, d);

    // Not a descent direction
    if (dg0 >= 0)
    {
        return 0;
    }

    scalar alphaLo = 0;
    scalar alphaHi = -1;  // negative = not yet set
    scalar alpha = 1.0;   // Standard initial step for L-BFGS

    // Track best step satisfying Armijo (fallback if curvature not met)
    scalar bestAlpha = 0;
    scalar bestF = f0;

    for (label iter = 0; iter < maxIter_; ++iter)
    {
        pointField xTrial(x + alpha * d);

        bool shrinkUpper = false;

        if (!allVolumesPositive(xTrial))
        {
            // Negative volumes: must use smaller step
            shrinkUpper = true;
        }
        else
        {
            evaluate(xTrial, fAlpha, gAlpha);
            const scalar dgAlpha = vDot(gAlpha, d);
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
            alpha = min(2.0 * alpha, 10.0);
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


scalar wolfeLineSearch::vDot(const vectorField& a, const vectorField& b)
{
    scalar result = 0;
    forAll(a, i)
    {
        result += a[i] & b[i];
    }
    return result;
}

}
// ************************************************************************* //
