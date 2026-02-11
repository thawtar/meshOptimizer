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

Description
    Wolfe line search for the sphericity mesh optimizer.

    Given a search direction d, finds step length alpha satisfying:
      - Armijo (sufficient decrease):  f(alpha) <= f(0) + c1*alpha*g0.d
      - Strong Wolfe (curvature):      |g(alpha).d| <= c2*|g0.d|
      - Volume safeguard:              all cell volumes > 0

    Uses bisection bracketing (zoom phase) when simple backtracking fails.

\*---------------------------------------------------------------------------*/

#ifndef wolfeLineSearch_H
#define wolfeLineSearch_H

#include "polyMesh.H"
#include "compositeObjective.H"

namespace Foam
{

class wolfeLineSearch
{
    const polyMesh& mesh_;
    const compositeObjective& objective_;
    const vectorField& directionMask_;
    const scalarField& pointWeight_;

    scalar c1_;
    scalar c2_;
    label maxIter_;

public:

    wolfeLineSearch
    (
        const polyMesh& mesh,
        const compositeObjective& objective,
        const vectorField& directionMask,
        const scalarField& pointWeight,
        scalar c1 = 1e-4,
        scalar c2 = 0.9,
        label maxIter = 20
    );

    // Evaluate minimization objective and gradient at given points
    //   f = -meanSphericity
    //   g[k] = -paperGrad[k] * M_k / nCells  (masked)
    void evaluate
    (
        const pointField& points,
        scalar& f,
        vectorField& g
    ) const;

    // Count cells with non-positive volume using cellGeometry
    label countNegativeVolumes(const pointField& points) const;

    // Count faces with negative pyramid volumes (inverted faces)
    // Uses OpenFOAM face::centre/areaNormal (safe for quality check)
    label countNegativePyramids(const pointField& points) const;

    // Wolfe line search along direction d from position x
    // Returns alpha > 0 on success, 0 on failure
    // On success, sets fAlpha = f(x + alpha*d) and gAlpha = g(x + alpha*d)
    // maxAlpha caps the step length (for displacement clamping / relaxation)
    scalar search
    (
        const pointField& x,
        const vectorField& d,
        scalar f0,
        const vectorField& g0,
        scalar& fAlpha,
        vectorField& gAlpha,
        scalar maxAlpha = GREAT
    ) const;

    // Dot product of two vectorFields (sum of component-wise dot products)
    // With pointWeight: result = sum(weight[i] * (a[i] & b[i])), globally reduced
    // Without weight: all points weighted equally, globally reduced
    static scalar vDot
    (
        const vectorField& a,
        const vectorField& b,
        const scalarField& pointWeight = scalarField()
    );
};

}

#endif
