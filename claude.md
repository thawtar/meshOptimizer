# Sphericity Mesh Optimizer for OpenFOAM

## Project Overview

A mesh quality optimizer for OpenFOAM based on the **Sphericity** algorithm by Alexias & De Villiers. The tool repositions mesh vertices to maximize cell sphericity, which empirically improves all standard CFD quality metrics (non-orthogonality, skewness, cell determinant) without altering mesh topology.

**Reference paper:** `sphericity-paper-md.md`

---

## Algorithm Summary

### Sphericity (Objective Function)

Sphericity measures how close a cell is to a perfect sphere:

```
Sph = (6V/pi)^(1/3) / (S/pi)^(1/2)
```

- `V` = cell volume, `S` = cell surface area
- Sphere has Sph = 1.0 (maximum possible value)
- Maximizing sphericity makes cells more isotropic, reducing skewness and non-orthogonality

### Gradient Computation (Equations 2-10)

For each mesh point P surrounded by M cells:

```
G_P = (1/M) * sum(dSph_n / dP)  for n = 1..M
```

The sphericity derivative for a single cell (Eq. 3):

```
dSph/dP = -(6^(1/3) * pi^(1/6) * V^(1/3) * S'(P)) / (2 * S^(3/2))
         + (6^(1/3) * pi^(1/6) * V'(P)) / (3 * sqrt(S) * V^(2/3))
```

This requires:
1. **Face surface derivative** (Eq. 5-6): Faces decomposed into triangles from a weighted face centre. Chain rule: `dSf/dP = partialSf/partialP + (partialSf/partialCf) * (dCf/dP)`
2. **Face centre** (Eq. 7): Weighted sum of edge centres (avoids cyclical dependency): `Cf = (1/2) * sum((Pi + Pi+1) * |Pi - Pi+1|) / sum(|Pi - Pi+1|)`
3. **Face centre derivative** (Eq. 8): Quotient rule differentiation of Eq. 7
4. **Cell volume derivative** (Eq. 9-10): Cell decomposed into pyramids from faces to cell centre: `Vp = (1/6) * sum((Cf - Cc) . ((Pi - Cc) x (Pi+1 - Cc)))`

### Optimization Method

- **L-BFGS** (Limited Memory BFGS) with global inverse Hessian approximation
- Point update: `P_new = P_old + lambda * H_global^{-1} * G_P` (Eq. 12-13)
- **Wolfe line search** to find step length lambda satisfying sufficient increase and curvature conditions
- The global Hessian is always positive definite (sphericity is generally convex except for inverted cells)

### Constraints

1. **Boundary points**: Slide on tangent plane, project back to original surface. Preserves domain geometry.
2. **Feature edges**: Points on sharp edges (angle > threshold) slide along edge direction only.
3. **Feature points**: Points where >2 feature edges meet are frozen.
4. **Layer cells**: Constrain displacement in wall-normal (layer growth) direction. Add volume deviation objective to prevent shrinkage.

### Volume Deviation (Layer Cell Supplement)

```
V_dev(P) = (1/M) * sum(((Vi - V_mean) / V_mean)^2)     [Eq. 14]
F_obj = Sph * (1 - V_dev)                                [Eq. 16]
dF_obj/dP = dSph/dP * (1 - V_dev) - Sph * dV_dev/dP     [Eq. 17]
```

---

## Architecture

### Project Structure

```
meshOptimizer/
  src/
    sphericityOptimizeMesh/        # Main application (executable)
      sphericityOptimizeMesh.C
      Make/files, Make/options
    libSphericity/                 # Core library
      Make/files, Make/options
      objective/
        meshObjectiveFunction.H/C  # Abstract base
        sphericityObjective/       # Eq. 1-3
        volumeDeviationObjective/  # Eq. 14-15
        compositeObjective/        # Eq. 16-17
      geometry/
        faceGeometry.H/C           # Eq. 5-8 (face area, face centre, derivatives)
        cellGeometry.H/C           # Eq. 4, 9-10 (cell surface, volume, derivatives)
      optimizer/
        meshOptimizer.H/C          # Abstract base
        lbfgsOptimizer/            # L-BFGS two-loop recursion (Eq. 12-13)
        wolfeLineSearch/           # Wolfe conditions for step length
      constraints/
        pointConstraint.H/C        # Abstract base (RTS)
        interiorPointConstraint/   # Unconstrained
        boundarySlideConstraint/   # Tangent-plane + surface projection
        featureEdgeConstraint/     # Edge-tangent only
        featurePointConstraint/    # Frozen
        layerCellConstraint/       # Wall-normal locked
        constraintManager.H/C      # Point classification + dispatch
      meshMotion/
        sphericityMotionSolver.H/C # OpenFOAM motionSolver integration
      quality/
        meshQualityReporter.H/C    # Non-ortho, skewness, determinant reporting
  test_cases/
  Allwmake
  Allwclean
```

### Key Design Decisions

1. **Separate library (`libSphericity`) from application** -- enables reuse in mesh motion solver, function objects, and unit tests.

2. **Do NOT use OpenFOAM's `face::centre()` or `face::areaNormal()` for gradient computation.** They use a different decomposition than Equation 7. Analytical gradients will not match. Use them only for reporting.

3. **Minimize negative sphericity** (standard minimization L-BFGS) rather than maximize -- avoids sign confusion in the optimizer.

4. **Static geometry functions** (`cellGeometry`, `faceGeometry`) with caching at the objective level. Pure functions are testable; the objective caches face centres per iteration.

5. **Strategy pattern for constraints** via OpenFOAM's RunTimeSelectionTable. Each constraint is a self-contained class.

6. **During Wolfe line search, do NOT call `fvMesh::movePoints()`** -- work with scratch `pointField` and recompute sphericity directly via geometry functions. Only call `movePoints()` once after step acceptance.

7. **Face orientation**: OpenFOAM stores face points counter-clockwise from owner side. Cross products in Eq. 5 must respect this winding.

8. **2D meshes**: Detect `empty` patches and freeze points in the empty direction.

### OpenFOAM Dependencies

| Component | OpenFOAM Classes |
|-----------|-----------------|
| Mesh access | `fvMesh`, `polyMesh::points()`, `faces()`, `cells()`, `pointCells()` |
| Boundary | `polyBoundaryMesh`, `polyPatch::meshPoints()` |
| Feature detection | `surfaceFeatures` (angle-based edge detection) |
| Surface projection | `triSurfaceMesh`, `triSurfaceSearch` (octree nearest-point) |
| Parallel sync | `syncTools::syncPointList`, `Pstream::reduce` |
| Mesh motion | `motionSolver` base class, `pointMesh`, `pointVectorField` |
| Quality checks | `polyMeshGeometry`, `cellQuality` |
| Build system | `wmake`, `Make/files`, `Make/options` |
| I/O | `IOdictionary` (reads `system/sphericityOptimizeDict`) |

### Parallel Strategy

- Each MPI rank computes gradients for local points
- Processor-boundary points: partial contributions summed via `syncTools::syncPointList(plusEqOp<vector>)`
- Cell count M per point also synced across processors for correct averaging
- L-BFGS dot products (s^T y, y^T y) globally reduced via `Pstream::reduce`
- Line search objective evaluated locally, reduced globally
- Decision broadcast from master

---

## Configuration

User provides `system/sphericityOptimizeDict`:

```cpp
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      sphericityOptimizeDict;
}

optimizer
{
    type            lbfgs;
    maxIterations   200;
    tolerance       1e-6;
    memoryDepth     10;        // L-BFGS history pairs (reduce to 5 for >1M points)

    lineSearch
    {
        c1              1e-4;  // Armijo sufficient decrease
        c2              0.9;   // Curvature condition
        maxStepLength   1.0;
        maxLineSearchIter 20;
    }
}

constraints
{
    featureAngle    30;        // Degrees; edges sharper than this are feature edges
    detectLayers    true;
    layerAspectRatioThreshold 4.0;

    patches
    {
        inlet   { type fixed; }
        outlet  { type fixed; }
        walls   { type slide; }
    }
}

objective
{
    type            composite;
    volumeDeviation
    {
        enabled     true;      // Active only for detected layer cells
    }
}

reporting
{
    reportInterval  10;
    writeIntermediate false;
}
```

---

## Data Flow

```
Read polyMesh
    |
Classify points (interior / boundary-slide / feature-edge / feature-point / layer)
    |
Report initial quality
    |
OPTIMIZATION LOOP:
    |-- Compute face centres (Eq. 7) and cache
    |-- Compute cell volumes (Eq. 9-10) and surfaces (Eq. 4-5)
    |-- Compute sphericity per cell (Eq. 1)
    |-- Compute gradient per point (Eq. 2-3, chain rule through Eq. 5-10)
    |-- If layers: blend with volume deviation gradient (Eq. 17)
    |-- Apply constraints (remove forbidden displacement components)
    |-- L-BFGS: compute search direction via two-loop recursion
    |-- Wolfe line search: find step length (evaluate objective on scratch pointField)
    |-- Update point positions
    |-- Project constrained points back to surfaces
    |-- fvMesh::movePoints (single call)
    |-- Update L-BFGS history (s, y pairs)
    |-- Convergence check (gradient norm or objective change)
    |
Report final quality
Write optimized mesh
```

---

## Implementation Phases

### Phase 1: Core Geometry and Sphericity
- `faceGeometry`: face centre (Eq. 7), face area (Eq. 5), derivatives (Eq. 6, 8)
- `cellGeometry`: cell volume (Eq. 9-10), cell surface (Eq. 4), derivatives
- `sphericityObjective`: sphericity value and gradient (Eq. 1-3)
- Finite-difference gradient verification tests on known shapes (cube, tet, prism)
- Test on 16-cell cavity case

### Phase 2: L-BFGS Optimizer
- `lbfgsOptimizer`: two-loop recursion, history management
- `wolfeLineSearch`: backtracking with strong Wolfe conditions
- Verify monotonic objective increase on cavity case

### Phase 3: Constraints
- `constraintManager`: point classification
- `boundarySlideConstraint`: tangent-plane + `triSurfaceSearch` projection
- `featureEdgeConstraint` and `featurePointConstraint`
- Test on 3D case with curved boundaries

### Phase 4: Layer Handling
- `layerCellConstraint`: heuristic detection (aspect ratio + wall adjacency)
- `volumeDeviationObjective` (Eq. 14-15)
- `compositeObjective` (Eq. 16-17)
- Test on snappyHexMesh output with boundary layers

### Phase 5: Parallelism
- `syncTools` calls in gradient computation
- Global reductions in L-BFGS
- Serial/parallel equivalence test

### Phase 6: Mesh Motion Integration
- `sphericityMotionSolver` extending OpenFOAM's `motionSolver`
- Integration with `dynamicFvMesh`
- Box rotation test case

### Phase 7: Industrial Validation
- Ahmed body, pump, S-bend duct test cases
- Performance profiling
- Documentation

---

## Critical Implementation Notes

1. **Gradient verification is mandatory.** Implement finite-difference checks for every derivative (face centre, face area, pyramid volume, sphericity). A single sign error causes divergence.

2. **Guard against zero-length edges** in face centre computation (Eq. 7 denominator). Use `max(edgeLength, SMALL)`.

3. **Reject steps that create negative volumes** during line search. Check `V > 0` for all cells at each trial point.

4. **L-BFGS memory**: `2 * m * 3N` scalars. Default `m = 10`; reduce to 5 for meshes above 1M points.

5. **Cell centre for volume pyramids**: `Cc = (1/K) * sum(Cf_k)` where Cf_k are weighted face centres from Eq. 7. Its derivative follows from dCf/dP via chain rule.

6. **Point P can appear in multiple edges of the same face.** The face centre derivative must sum contributions from all edges containing P.

7. **Paper uses maximization.** Convert to minimization of `-Sph` for cleaner L-BFGS implementation (standard form).

---

## Test Cases

| Case | Location | Purpose |
|------|----------|---------|
| Cavity (bad mesh) | `test_cases/cavity/constant/polyMesh_intentionally_bad/` | Development and gradient verification (16 cells, 50 points) |
| Known shapes | Generated in tests | Analytical sphericity values for cube (~0.806), regular tet, prism |

---

## Quality Metrics (for Validation)

The optimizer should improve these metrics (OpenFOAM definitions):
- **Non-orthogonality**: Angle between cell-centre connecting line and face normal. Optimal = 0.
- **Skewness**: Distance between face-centre-line intersection and face centre. Optimal = 0.
- **Cell determinant**: Determinant of cell Jacobian matrix. Optimal = 1.

Reference results from paper (Ahmed body, Table 5):
- Max non-orthogonality: 48.68 -> 47.23
- Max skewness: 3.16 -> 2.23
- Min determinant: 0.617 -> 0.749
- CPU time reduction: ~7.3% due to better convergence
