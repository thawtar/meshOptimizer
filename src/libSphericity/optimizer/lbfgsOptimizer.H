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
    L-BFGS optimizer for sphericity-based mesh quality improvement.

    Implements Nocedal's two-loop recursion (Algorithm 7.4) with:
      - Circular buffer for (s, y) history pairs
      - Automatic scaling via gamma = (s^T y) / (y^T y)
      - 2D mesh support: empty-direction components frozen via direction mask
      - Wolfe line search with volume safeguard

    The optimizer minimizes f = -meanSphericity (converting the paper's
    maximization into standard minimization form).

    References:
      - Alexias & De Villiers, sphericity mesh quality metric
      - Nocedal & Wright, Numerical Optimization, Algorithm 7.4

\*---------------------------------------------------------------------------*/

#ifndef lbfgsOptimizer_H
#define lbfgsOptimizer_H

#include "polyMesh.H"
#include "compositeObjective.H"
#include "wolfeLineSearch.H"

namespace Foam
{

// Forward declaration
class constraintManager;

class lbfgsOptimizer
{
    const polyMesh& mesh_;
    const constraintManager* constraints_;
    compositeObjective objective_;
    vectorField directionMask_;
    scalarField pointWeight_;
    wolfeLineSearch lineSearch_;

    // L-BFGS circular buffer
    List<vectorField> sHistory_;   // s_k = x_{k+1} - x_k
    List<vectorField> yHistory_;   // y_k = g_{k+1} - g_k
    scalarField rho_;              // rho_k = 1 / (y_k^T s_k)
    label memoryDepth_;
    label historyCount_;
    label historyStart_;

    label maxIterations_;
    scalar gradientTolerance_;
    label iterationCount_;

    // Robustness parameters
    scalar relaxation_;                // Global under-relaxation factor
    scalar maxDisplacementFraction_;   // Max displacement as fraction of cell size
    scalarField charLength_;           // Per-point characteristic length

    // Apply direction mask: zero empty-direction components
    void applyMask(vectorField& v) const;

    // Push (s, y) pair to circular buffer, compute rho
    void pushHistory(const vectorField& s, const vectorField& y);

    // L-BFGS two-loop recursion (Nocedal Algorithm 7.4)
    // Returns search direction d = -H*g
    vectorField twoLoopRecursion(const vectorField& g) const;

public:

    lbfgsOptimizer
    (
        const polyMesh& mesh,
        label maxIterations = 100,
        scalar gradientTolerance = 1e-6,
        label memoryDepth = 10,
        const constraintManager* constraints = nullptr,
        scalar relaxation = 1.0,
        scalar maxDisplacementFraction = 0.5,
        scalar c1 = 1e-4,
        scalar c2 = 0.9,
        label maxLineSearchIter = 20
    );

    // Run optimization, return optimized point positions
    // Does NOT call mesh.movePoints() -- caller is responsible
    pointField optimize();

    // Number of iterations completed in last optimize() call
    label iterationCount() const;

    // Build direction mask from empty patches
    // Returns vectorField of size nPoints with (1,1,0) for z-empty, etc.
    // All components 1 for 3D meshes (no masking)
    static vectorField buildDirectionMask(const polyMesh& mesh);

    // Build layer point mask from constraint manager
    // Returns boolList(nPoints, false) if no constraints or no layers
    static boolList buildLayerMask
    (
        const polyMesh& mesh,
        const constraintManager* constraints
    );

    // Build per-point characteristic length (cbrt of min adjacent cell volume)
    static scalarField buildCharLength(const polyMesh& mesh);

    // Build per-point weight for shared processor boundary points
    // Weight = 1/N where N = number of ranks sharing the point
    // Used to avoid double-counting in dot products
    static scalarField buildPointWeight(const polyMesh& mesh);
};

}

#endif
