# Sphericity Mesh Optimizer for OpenFOAM

## Project Overview

A mesh quality optimizer for OpenFOAM based on the **Sphericity** algorithm by Alexias & De Villiers. The tool repositions mesh vertices to maximize cell sphericity, which empirically improves all standard CFD quality metrics (non-orthogonality, skewness, cell determinant) without altering mesh topology.

**Reference paper:** `sphericity-paper-md.md`
**Detailed implementation history:** [IMPLEMENTATION_LOG.md](IMPLEMENTATION_LOG.md)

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
      sphericityOptimizeMesh.C     # Full optimizer driver with dict config + parallel
      Make/files, Make/options
    testSphericity/                # FD gradient verification test app
      testSphericity.C             # 24 tests (6 FD + 5 optimizer + 4 constraint + 4 layer + 2 robustness + 3 parallel)
      Make/files, Make/options
    libSphericity/                 # Core library
      Make/files, Make/options
      objective/
        sphericityObjective.H/C    # Eq. 1-3 + parallel gradient sync
        volumeDeviationObjective.H/C # Eq. 14-15 + batch parallel methods
        compositeObjective.H/C    # Eq. 16-17 + parallel avgSph/V_dev sync
      geometry/
        faceGeometry.H/C           # Eq. 5-8, 10 + derivatives
        cellGeometry.H/C           # Eq. 4, 9 + derivatives
      optimizer/
        lbfgsOptimizer.H/C         # L-BFGS + pointWeight + parallel syncs
        wolfeLineSearch.H/C        # Wolfe conditions + weighted vDot + global reduces
      constraints/
        constraintManager.H/C      # Point classification + dispatch + layer detection + parallel sync
      meshMotion/
        sphericityMotionSolver.H/C # [Phase 6] OpenFOAM motionSolver integration
      quality/
        meshQualityReporter.H/C    # Sphericity/volume statistics + global reduces
  test_cases/
  Allwmake
  Allwclean
```

### Key Design Decisions

1. **Separate library (`libSphericity`) from application** -- enables reuse in mesh motion solver, function objects, and unit tests.
2. **Do NOT use OpenFOAM's `face::centre()` or `face::areaNormal()` for gradient computation.** They use a different decomposition than Equation 7. Use them only for reporting/quality checks.
3. **Minimize negative sphericity** (standard minimization L-BFGS) rather than maximize.
4. **Static geometry functions** (`cellGeometry`, `faceGeometry`) with caching at the objective level.
5. **During Wolfe line search, do NOT call `fvMesh::movePoints()`** -- work with scratch `pointField`. Only call `movePoints()` once after step acceptance.
6. **Face orientation**: OpenFOAM stores face points counter-clockwise from owner side.
7. **2D meshes**: Detect `empty` patches and freeze points in the empty direction.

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

### Parallel Strategy (Phase 5)

- Accumulate-sync-divide pattern for gradients (raw sum + count, sync both, then divide)
- Point weight `1/N` (N = ranks sharing point) prevents double-counting in L-BFGS dot products
- Constraint types synced via `maxEqOp` (most restrictive wins), normals via `plusEqOp` + renormalize
- Direction mask synced via `minEqOp<vector>` (zero propagates), char length via `minEqOp<scalar>`
- Line search `maxAlpha` globally reduced via `minOp` (most conservative limit)
- Volume/pyramid checks globally reduced (`returnReduceAnd`, `sumOp`)
- All sync calls are no-ops in serial (zero overhead)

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
    maxIterations   200;           // Max L-BFGS iterations
    tolerance       1e-8;          // Gradient norm convergence criterion
    memoryDepth     5;             // L-BFGS history pairs (5 for small meshes, reduce for >1M points)
    relaxation      1.0;           // Global under-relaxation factor (caps maxAlpha; 1.0 = no effect)
    maxDisplacementFraction 0.9;   // Max displacement as fraction of cbrt(minCellVol)

    lineSearch
    {
        c1              1e-4;      // Armijo sufficient decrease
        c2              0.3;       // Curvature condition (lower = safer, more iterations)
        maxIter         50;        // Max line search iterations
    }
}

constraints
{
    featureAngle    30;            // Degrees; edges sharper than this are feature edges
    detectLayers    true;
    layerAspectRatioThreshold 4.0;

    patches
    {
        inlet   { type fixed; }
        outlet  { type fixed; }
        walls   { type slide; }
    }
}
```

All optimizer entries are optional with sensible defaults (maxIterations=100, tolerance=1e-6, memoryDepth=10, relaxation=1.0, maxDisplacementFraction=0.5, c1=1e-4, c2=0.9, maxIter=20). **Recommended tuned values** for quality-focused optimization: `c2=0.3`, `maxDisplacementFraction=0.9`, `memoryDepth=5`, `maxIter=50`.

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
    |-- Compute maxAlpha from displacement clamping + relaxation
    |-- Wolfe line search: find step length (evaluate objective on scratch pointField)
    |     |-- Reject steps with negative volumes or increased inverted pyramids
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

## Implementation Status

All completed phases are documented in detail in [IMPLEMENTATION_LOG.md](IMPLEMENTATION_LOG.md).

| Phase | Status | Summary |
|-------|--------|---------|
| 1: Core Geometry | COMPLETE | faceGeometry, cellGeometry, sphericityObjective; 6 FD tests pass |
| 2: L-BFGS Optimizer | COMPLETE | wolfeLineSearch, lbfgsOptimizer, meshQualityReporter; cavity 0.652->0.735 mean sph |
| 3: Constraints | COMPLETE | constraintManager (slide/feature/fixed); cavity constrained 0.652->0.707 |
| 4: Layer Handling | COMPLETE | volumeDeviationObjective, compositeObjective, layer detection; Eq. 14-17 |
| 5: Parallelism | COMPLETE | MPI via syncTools+Pstream; serial/parallel results match exactly |
| Robustness | COMPLETE | Pyramid check, displacement clamping, under-relaxation; checkMesh passes |
| Parameter Tuning | COMPLETE | 40+ sweep runs; optimal: c2=0.3, frac=0.9, fixed boundaries |
| 6: Mesh Motion | TODO | `sphericityMotionSolver` extending OpenFOAM's `motionSolver` |
| 7: Industrial Validation | TODO | Ahmed body, pump, S-bend duct test cases |

**24 tests all pass** (6 FD + 5 optimizer + 4 constraint + 4 layer + 2 robustness + 3 parallel).

**Optimal cavity results:** non-ortho 103->65.8 (-36%), skewness 2.75->2.05 (-25%), 1 inverted face->0, checkMesh OK.

---

## Critical Implementation Notes

1. **Gradient verification is mandatory.** Implement finite-difference checks for every derivative. A single sign error causes divergence.

2. **Guard against zero-length edges** in face centre computation (Eq. 7 denominator). Use `max(edgeLength, SMALL)`.

3. **Reject steps that create negative volumes** during line search. Check `V > 0` for all cells at each trial point.

4. **L-BFGS memory**: `2 * m * 3N` scalars. Default `m = 10`; reduce to 5 for meshes above 1M points.

5. **Cell centre for volume pyramids**: `Cc = (1/K) * sum(Cf_k)` where Cf_k are weighted face centres from Eq. 7.

6. **Point P can appear in multiple edges of the same face.** The face centre derivative must sum contributions from all edges containing P.

7. **Paper uses maximization.** Convert to minimization of `-Sph` for standard L-BFGS.

8. **Eq. 2 gradient vs. mean sphericity gradient.** `G_P = (1/M) * sum(dSph_n/dP)` is NOT `d(meanSph)/dP`. Relationship: `d(meanSph)/dP = G_P * M / nCells`. FD tests must account for this.

9. **FD tests need absolute tolerance** (~1e-8) for near-zero values. Relative tolerance alone causes false failures.

10. **Do NOT store `mesh.pointCells()` as a member reference.** It's demand-driven data invalidated by `fvMesh::movePoints()`. Always access directly.

11. **`face::areaNormal()` is safe for direction detection** but NOT for gradient computation.

12. **Test case cleanup.** Before re-running: `rm -rf 0.005 && cp -r constant/polyMesh_intentionally_bad constant/polyMesh`. Optimizer writes to deltaT directory (0.005).

13. **`degToRad()` is not a scalar function in v2406.** Use `angle * constant::mathematical::pi / 180.0`.

14. **`-lsurfMesh` required for `triSurface`/`triSurfaceSearch`.** Add to `Make/options`.

15. **L-BFGS `s` vector must use actual displacement after snap-back**, not `alpha * d`.

16. **Feature edge detection for 2D mesh corners.** 1 feature edge in z-direction -> FEATURE_EDGE -> z-mask zeros it -> effectively frozen.

17. **Constraint projection order matters.** (1) project gradient, (2) project direction, (3) project points, (4) project new gradient. Skipping any causes instability.

18. **`polyMesh::faceNeighbour()` not `polyMesh::neighbour()`.** The `neighbour_` member is private.

19. **V_dev derivative correction term is NOT zero.** Full derivative includes `-2 * V_dev * dVbar/dP / Vbar`. Omitting causes FD failures.

20. **Constructor member order: `constraints_` before `objective_` in `lbfgsOptimizer`.** Layer mask extraction must happen before compositeObjective construction.

21. **Composite gradient is a regularizer, not a scalar objective.** Line search scalar remains `-meanSphericity`. Volume deviation only affects gradient direction (Eq. 17).

22. **Layer detection threshold for testing.** Use `threshold = 0.0` to force layer detection; `threshold = 4.0` correctly yields 0 layer cells on cavity.

23. **Use `countNegativePyramids`, not `allPyramidsPositive`.** Bad mesh starts with inversions; reject steps that increase count.

24. **`face::centre()` and `face::areaNormal()` are safe for pyramid quality checks.** Only gradient computation is restricted.

25. **Pyramid sign for boundary faces.** Boundary faces always owned, no sign flip. Internal faces: check `faceNeighbour` for sign.

26. **Displacement clamping uses global min maxAlpha.** Conservative but prevents any single cell from being distorted.

27. **Wolfe c2 is the most impactful tuning knob.** Lower c2 = shorter, safer steps = better quality. Always tune c2 first.

28. **Fixed boundaries preserve skewness.** Sliding boundaries improve sphericity but can double skewness.

29. **Low c2 and high maxDisplacementFraction complement each other.** Safety + convergence.

30. **Processor patches must be skipped in constraint classification.** Add `isA<processorPolyPatch>` checks alongside `isA<emptyPolyPatch>`.

31. **Point weight for parallel dot products.** Weight = `1/N` where N = ranks sharing point. Built by: set all to 1.0, sync(plusEqOp), invert.

32. **Accumulate-sync-divide pattern for gradients.** Do NOT divide by M locally then sync. Accumulate raw sums, sync, then divide.

33. **Layer normal sync bug.** After `plusEqOp` sync, ALL LAYER_CELL points must renormalize (additive sync doubles existing normals).

34. **FD gradient tests are serial-only in parallel.** Perturbation on one rank doesn't propagate.

35. **`reconstructPar` fails on optimizer output.** Use `mpirun checkMesh -parallel` instead.

36. **`minEqOp<vector>` for direction mask sync.** Component-wise min ensures zero propagates from any rank.

---

## Build Notes

- **OpenFOAM version**: v2406 (ESI/OpenCFD)
- **Source env**: `. /usr/lib/openfoam/openfoam2406/etc/bashrc`
- **Library install**: `$(FOAM_USER_LIBBIN)` -- NOT `$(FOAM_USER_LIBDIR)` (which is empty)
- **User app bin**: `$(FOAM_USER_APPBIN)`
- **Include paths**: Applications must use `-I../libSphericity/lnInclude` (not `-I../libSphericity`)
- **Header includes**: Use flat names via lnInclude symlinks (e.g. `#include "sphericityObjective.H"` not `#include "objective/sphericityObjective.H"`)
- **`.gitignore`**: Must exclude `lnInclude/` and `Make/linux64*` (symlinks and build artifacts break Windows Git)

---

## Test Cases

| Case | Location | Status | Purpose |
|------|----------|--------|---------|
| Cavity (bad mesh) | `test_cases/cavity/constant/polyMesh_intentionally_bad/` | Active | FD gradient verification (16 cells, 50 points, 2D empty-patch mesh) |
| Cavity (before) | `test_cases/cavity_berfore/` | Reference | Unmodified cavity mesh for comparison |
| Known shapes | Generated in tests | Planned | Analytical sphericity values for cube (~0.806), regular tet, prism |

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
