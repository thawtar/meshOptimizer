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

#include "lbfgsOptimizer.H"
#include "constraintManager.H"
#include "cellGeometry.H"
#include "emptyPolyPatch.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

lbfgsOptimizer::lbfgsOptimizer
(
    const polyMesh& mesh,
    label maxIterations,
    scalar gradientTolerance,
    label memoryDepth,
    const constraintManager* constraints,
    scalar relaxation,
    scalar maxDisplacementFraction,
    scalar c1,
    scalar c2,
    label maxLineSearchIter
)
:
    mesh_(mesh),
    constraints_(constraints),
    objective_(mesh, buildLayerMask(mesh, constraints)),
    directionMask_(buildDirectionMask(mesh)),
    pointWeight_(buildPointWeight(mesh)),
    lineSearch_(mesh, objective_, directionMask_, pointWeight_, c1, c2, maxLineSearchIter),
    sHistory_(memoryDepth),
    yHistory_(memoryDepth),
    rho_(memoryDepth, 0),
    memoryDepth_(memoryDepth),
    historyCount_(0),
    historyStart_(0),
    maxIterations_(maxIterations),
    gradientTolerance_(gradientTolerance),
    iterationCount_(0),
    relaxation_(relaxation),
    maxDisplacementFraction_(maxDisplacementFraction),
    charLength_(buildCharLength(mesh))
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void lbfgsOptimizer::applyMask(vectorField& v) const
{
    forAll(v, i)
    {
        v[i] = cmptMultiply(v[i], directionMask_[i]);
    }
}


void lbfgsOptimizer::pushHistory
(
    const vectorField& s,
    const vectorField& y
)
{
    // Check curvature condition: y^T s > 0 (weighted for shared points)
    const scalar yTs = wolfeLineSearch::vDot(y, s, pointWeight_);
    if (yTs <= SMALL)
    {
        // Skip update: Hessian approximation would be invalid
        return;
    }

    const label idx = (historyStart_ + historyCount_) % memoryDepth_;

    if (historyCount_ < memoryDepth_)
    {
        historyCount_++;
    }
    else
    {
        // Buffer full: overwrite oldest and advance start
        historyStart_ = (historyStart_ + 1) % memoryDepth_;
    }

    sHistory_[idx] = s;
    yHistory_[idx] = y;
    rho_[idx] = 1.0 / yTs;
}


vectorField lbfgsOptimizer::twoLoopRecursion(const vectorField& g) const
{
    // Nocedal Algorithm 7.4: L-BFGS two-loop recursion
    // Returns search direction d = -H * g

    if (historyCount_ == 0)
    {
        // No history: steepest descent
        return -g;
    }

    vectorField q(g);
    scalarField alpha(historyCount_);

    // First loop: newest to oldest
    for (label j = historyCount_ - 1; j >= 0; --j)
    {
        const label idx = (historyStart_ + j) % memoryDepth_;
        alpha[j] = rho_[idx] * wolfeLineSearch::vDot(sHistory_[idx], q, pointWeight_);

        forAll(q, k)
        {
            q[k] -= alpha[j] * yHistory_[idx][k];
        }
    }

    // Initial Hessian scaling: gamma = (s^T y) / (y^T y) for newest pair
    const label newestIdx =
        (historyStart_ + historyCount_ - 1) % memoryDepth_;
    const scalar yTy =
        wolfeLineSearch::vDot(yHistory_[newestIdx], yHistory_[newestIdx], pointWeight_);
    const scalar sTy =
        wolfeLineSearch::vDot(sHistory_[newestIdx], yHistory_[newestIdx], pointWeight_);
    const scalar gamma = sTy / max(yTy, SMALL);

    // r = gamma * q (scaled identity initial Hessian)
    vectorField r(q.size());
    forAll(r, k)
    {
        r[k] = gamma * q[k];
    }

    // Second loop: oldest to newest
    for (label j = 0; j < historyCount_; ++j)
    {
        const label idx = (historyStart_ + j) % memoryDepth_;
        const scalar beta =
            rho_[idx] * wolfeLineSearch::vDot(yHistory_[idx], r, pointWeight_);

        forAll(r, k)
        {
            r[k] += (alpha[j] - beta) * sHistory_[idx][k];
        }
    }

    // Negate: d = -H*g
    forAll(r, k)
    {
        r[k] = -r[k];
    }

    return r;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

pointField lbfgsOptimizer::optimize()
{
    iterationCount_ = 0;
    historyCount_ = 0;
    historyStart_ = 0;

    const label nPoints = mesh_.nPoints();
    pointField x(mesh_.points());

    // Evaluate initial objective and gradient
    scalar f;
    vectorField g(nPoints, vector(Zero));
    lineSearch_.evaluate(x, f, g);

    // Project initial gradient to feasible space
    if (constraints_)
    {
        constraints_->projectGradient(g);
    }

    const label initialNegVols = lineSearch_.countNegativeVolumes(x);
    Info<< "L-BFGS: initial f = " << f
        << " (mean sphericity = " << -f << ")"
        << "  neg_vols = " << initialNegVols << endl;

    for (label iter = 0; iter < maxIterations_; ++iter)
    {
        // Check convergence: gradient norm (weighted for shared points)
        const scalar gNorm = Foam::sqrt(wolfeLineSearch::vDot(g, g, pointWeight_));

        if (gNorm < gradientTolerance_)
        {
            Info<< "L-BFGS: converged at iteration " << iter
                << ", gradient norm = " << gNorm << endl;
            break;
        }

        // Compute search direction
        vectorField d = twoLoopRecursion(g);
        applyMask(d);

        // Project direction to feasible space
        if (constraints_)
        {
            constraints_->projectDirection(d);
        }

        // Verify descent direction (weighted for shared points)
        const scalar dg = wolfeLineSearch::vDot(g, d, pointWeight_);
        if (dg >= 0)
        {
            // L-BFGS direction not descent: reset to steepest descent
            Info<< "L-BFGS: resetting to steepest descent at iter "
                << iter << endl;
            d = -g;
            applyMask(d);
            if (constraints_)
            {
                constraints_->projectDirection(d);
            }
            historyCount_ = 0;
            historyStart_ = 0;
        }

        // Compute max safe alpha from displacement clamping (global min)
        scalar maxAlpha = relaxation_;
        forAll(d, k)
        {
            const scalar magD = mag(d[k]);
            if (magD > SMALL)
            {
                const scalar limit =
                    maxDisplacementFraction_ * charLength_[k] / magD;
                maxAlpha = min(maxAlpha, limit);
            }
        }
        Foam::reduce(maxAlpha, minOp<scalar>());

        // Line search
        scalar fNew;
        vectorField gNew(nPoints, vector(Zero));
        const scalar alpha =
            lineSearch_.search(x, d, f, g, fNew, gNew, maxAlpha);

        if (alpha <= 0)
        {
            Info<< "L-BFGS: line search failed at iteration "
                << iter << endl;
            break;
        }

        // Save old position for s computation
        const pointField xOld(x);

        // Update position
        forAll(x, k)
        {
            x[k] += alpha * d[k];
        }

        // Snap points back to constraint surfaces
        if (constraints_)
        {
            constraints_->projectPoints(x);
        }

        // Project new gradient for consistent L-BFGS history
        if (constraints_)
        {
            constraints_->projectGradient(gNew);
        }

        // Compute s = x_{k+1} - x_k and y = g_{k+1} - g_k
        // (s includes snap-back displacement, y uses projected gradients)
        vectorField s(nPoints);
        vectorField y(nPoints);
        forAll(s, k)
        {
            s[k] = x[k] - xOld[k];
            y[k] = gNew[k] - g[k];
        }

        // Push history (skips if y^T s <= 0)
        pushHistory(s, y);

        f = fNew;
        g = gNew;
        iterationCount_++;

        if (iter % 10 == 0 || iter < 5)
        {
            const scalar gNormNew =
                Foam::sqrt(wolfeLineSearch::vDot(g, g, pointWeight_));
            const label curNegVols = lineSearch_.countNegativeVolumes(x);
            Info<< "  Iter " << iter << ": f = " << f
                << "  mean_sph = " << -f
                << "  neg_vols = " << curNegVols
                << "  |g| = " << gNormNew
                << "  alpha = " << alpha << endl;
        }
    }

    Info<< "L-BFGS: final f = " << f
        << " (mean sphericity = " << -f << ")"
        << ", iterations = " << iterationCount_ << endl;

    return x;
}


label lbfgsOptimizer::iterationCount() const
{
    return iterationCount_;
}


vectorField lbfgsOptimizer::buildDirectionMask(const polyMesh& mesh)
{
    vectorField mask(mesh.nPoints(), vector(1, 1, 1));

    const polyBoundaryMesh& bm = mesh.boundaryMesh();

    forAll(bm, patchI)
    {
        if (isA<emptyPolyPatch>(bm[patchI]))
        {
            const polyPatch& pp = bm[patchI];

            if (pp.size() > 0)
            {
                // Get face normal of first face on empty patch
                const face& f = mesh.faces()[pp.start()];
                vector n = f.areaNormal(mesh.points());
                n /= mag(n) + SMALL;

                // Zero the mask component aligned with empty direction
                for (label comp = 0; comp < 3; ++comp)
                {
                    if (mag(n[comp]) > 0.5)
                    {
                        // This component is the empty direction
                        forAll(mask, ptI)
                        {
                            mask[ptI][comp] = 0;
                        }
                    }
                }
            }
        }
    }

    // Sync: zero propagates from any rank (component-wise min)
    syncTools::syncPointList
    (
        mesh, mask, minEqOp<vector>(), vector(1, 1, 1)
    );

    return mask;
}


boolList lbfgsOptimizer::buildLayerMask
(
    const polyMesh& mesh,
    const constraintManager* constraints
)
{
    if (constraints)
    {
        return constraints->layerPointMask();
    }
    return boolList(mesh.nPoints(), false);
}


scalarField lbfgsOptimizer::buildCharLength(const polyMesh& mesh)
{
    const label nPoints = mesh.nPoints();
    const cellList& cells = mesh.cells();
    const faceList& faces = mesh.faces();
    const labelList& faceOwner = mesh.faceOwner();
    const labelListList& pointCells = mesh.pointCells();

    scalarField charLen(nPoints, GREAT);

    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const labelList& pc = pointCells[ptI];

        scalar minVol = GREAT;
        forAll(pc, ci)
        {
            const scalar V = cellGeometry::cellVolume
            (
                mesh.points(), cells[pc[ci]], faces, faceOwner, pc[ci]
            );
            minVol = min(minVol, mag(V));
        }

        if (minVol > SMALL)
        {
            charLen[ptI] = Foam::cbrt(minVol);
        }
        else
        {
            // Fallback for degenerate cells
            charLen[ptI] = SMALL;
        }
    }

    // Sync: smallest char length wins for shared points
    syncTools::syncPointList
    (
        mesh, charLen, minEqOp<scalar>(), GREAT
    );

    return charLen;
}


scalarField lbfgsOptimizer::buildPointWeight(const polyMesh& mesh)
{
    const label nPoints = mesh.nPoints();
    scalarField weight(nPoints, 1.0);

    // Sum 1.0 per rank that owns the point: shared points get N > 1
    syncTools::syncPointList
    (
        mesh, weight, plusEqOp<scalar>(), scalar(0)
    );

    // Invert: weight = 1/N
    forAll(weight, ptI)
    {
        weight[ptI] = 1.0 / max(weight[ptI], SMALL);
    }

    return weight;
}

}
// ************************************************************************* //
