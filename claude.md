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
      sphericityOptimizeMesh.C     # [Phase 5 - DONE] Full optimizer driver with dict config + parallel
      Make/files, Make/options
    testSphericity/                # FD gradient verification test app
      testSphericity.C             # [Phase 5 - DONE] 24 tests (6 FD + 5 optimizer + 4 constraint + 4 layer + 2 robustness + 3 parallel)
      Make/files, Make/options
    libSphericity/                 # Core library
      Make/files, Make/options
      objective/
        sphericityObjective.H/C    # [Phase 5 - DONE] Eq. 1-3 + parallel gradient sync
        volumeDeviationObjective.H/C # [Phase 5 - DONE] Eq. 14-15 + batch parallel methods
        compositeObjective.H/C    # [Phase 5 - DONE] Eq. 16-17 + parallel avgSph/V_dev sync
      geometry/
        faceGeometry.H/C           # [Phase 1 - DONE] Eq. 5-8, 10 + derivatives
        cellGeometry.H/C           # [Phase 1 - DONE] Eq. 4, 9 + derivatives
      optimizer/
        lbfgsOptimizer.H/C         # [Phase 5 - DONE] L-BFGS + pointWeight + parallel syncs
        wolfeLineSearch.H/C        # [Phase 5 - DONE] Wolfe conditions + weighted vDot + global reduces
      constraints/
        constraintManager.H/C      # [Phase 5 - DONE] Point classification + dispatch + layer detection + parallel sync
      meshMotion/
        sphericityMotionSolver.H/C # [Phase 6] OpenFOAM motionSolver integration
      quality/
        meshQualityReporter.H/C    # [Phase 5 - DONE] Sphericity/volume statistics + global reduces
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

### Parallel Strategy (Phase 5 -- IMPLEMENTED)

- Each MPI rank computes gradients for local points using accumulate-sync-divide pattern
- Processor-boundary points: partial `gradSum` and `pointCellCount` summed via `syncTools::syncPointList(plusEqOp)`, then divided
- Point weight `1/N` (N = ranks sharing point) prevents double-counting in L-BFGS dot products
- L-BFGS dot products (s^T y, y^T y) use weighted `vDot` + `Foam::reduce(sumOp)`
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

All optimizer entries are optional with sensible defaults (maxIterations=100, tolerance=1e-6, memoryDepth=10, relaxation=1.0, maxDisplacementFraction=0.5, c1=1e-4, c2=0.9, maxIter=20). The `optimizer` sub-dictionary itself is optional; if absent, hard-coded defaults are used. **Recommended tuned values** for quality-focused optimization: `c2=0.3`, `maxDisplacementFraction=0.9`, `memoryDepth=5`, `maxIter=50` (see Parameter Tuning section).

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

## Implementation Phases

### Phase 1: Core Geometry and Sphericity -- COMPLETE

Implemented and verified:

- **`faceGeometry.H/C`**: Static functions for face-level geometry and derivatives
  - `faceCentre()` -- weighted edge-centre face centre (Eq. 7)
  - `dFaceCentre_dPoint()` -- returns 3x3 tensor dCf/dP via quotient rule (Eq. 8)
  - `faceArea()` -- triangulated face area from face centre (Eq. 5)
  - `dFaceArea_dCf()` -- partial derivative of face area w.r.t. Cf
  - `dFaceArea_dPoint()` -- total derivative with chain rule through Cf (Eq. 6)
  - `pyramidVolume()` -- pyramid volume for one face (Eq. 10)
  - `dPyramidVolume_dPoint()` -- total derivative with chain rule through Cf and Cc

- **`cellGeometry.H/C`**: Static functions for cell-level geometry and derivatives
  - `cellCentre()` -- average of weighted face centres
  - `dCellCentre_dPoint()` -- tensor derivative, sum of face centre derivatives
  - `cellSurface()` -- sum of face areas (Eq. 4)
  - `dCellSurface_dPoint()` -- sum of face area derivatives (Eq. 6 per face)
  - `cellVolume()` -- sum of pyramid volumes (Eq. 9)
  - `dCellVolume_dPoint()` -- sum of pyramid volume derivatives

- **`sphericityObjective.H/C`**: Sphericity computation and gradient
  - `cellSphericity()` -- per-cell value (Eq. 1), supports scratch pointField
  - `meanSphericity()` -- average over all cells, supports scratch pointField
  - `dSphericity_dPoint()` -- per-cell gradient (Eq. 3), supports scratch pointField
  - `gradient()` -- per-point gradient averaged over surrounding cells (Eq. 2)

- **`testSphericity.C`**: Finite-difference verification (6 test suites)
  - All 6 tests pass with 0 failures on the 16-cell cavity mesh

- **Build system**: `Allwmake`, `Allwclean`, `Make/files`, `Make/options`

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Passed | Failed | Skipped (near-zero) |
|------|--------|--------|---------------------|
| Face centre gradient (Eq. 8) | 1584 | 0 | 1008 |
| Face area gradient (Eq. 5-6) | 288 | 0 | 0 |
| Cell volume gradient (Eq. 9-10) | 128 | 0 | 0 |
| Cell surface gradient (Eq. 4) | 128 | 0 | 0 |
| Per-cell sphericity gradient (Eq. 3) | 128 | 0 | 0 |
| Aggregated gradient consistency | 50 | 0 | 0 |

Mean sphericity on intentionally-bad mesh: **0.652** (range 0.470 -- 0.850).
The 1008 skipped face centre entries are z-direction derivatives on this 2D mesh (empty patches) -- correctly near-zero.

### Phase 2: L-BFGS Optimizer -- COMPLETE

Implemented and verified:

- **`wolfeLineSearch.H/C`**: Wolfe line search with volume and pyramid safeguards
  - `evaluate(points, f, g)` -- computes `f = -meanSphericity` and converts paper gradient to minimization gradient: `g[k] = -paperGrad[k] * M_k / nCells`, applies direction mask
  - `allVolumesPositive(points)` -- checks all cell volumes > 0 using `cellGeometry::cellVolume`
  - `countNegativePyramids(points)` -- counts faces with inverted pyramids using `face::centre`/`face::areaNormal` (safe for quality checks); accounts for owner/neighbour face orientation
  - `search(x, d, f0, g0, fAlpha, gAlpha, maxAlpha)` -- bracket-zoom Wolfe line search: initial `alpha = min(1.0, maxAlpha)`, rejects steps with negative volumes or increased inverted pyramid count, checks Armijo (`f <= f0 + c1*alpha*dg0`) and strong Wolfe (`|dgAlpha| <= c2*|dg0|`), expansion capped by `maxAlpha`, bisects bracket, falls back to best Armijo step
  - `vDot(a, b)` -- static vectorField dot product (`sum(a[i] & b[i])`)
  - Stores `const polyMesh& mesh_`, `const compositeObjective& objective_` (changed from `sphericityObjective&` in Phase 4), `const vectorField& directionMask_` (no stored `pointCells_` -- demand-driven data)

- **`lbfgsOptimizer.H/C`**: L-BFGS optimizer with Nocedal two-loop recursion
  - `buildDirectionMask(mesh)` -- static; detects `emptyPolyPatch` via `isA<>`, determines empty direction from face `areaNormal`, zeros mask component where `mag(n[comp]) > 0.5`
  - `applyMask(v)` -- zeroes empty-direction components via `cmptMultiply`
  - `pushHistory(s, y)` -- circular buffer; skips update if `y^T s <= SMALL` (preserves positive-definite Hessian approximation)
  - `twoLoopRecursion(g)` -- Nocedal Algorithm 7.4: first loop (newest-to-oldest) computes alpha, second loop (oldest-to-newest) computes beta, initial Hessian scaling `gamma = (s^T y)/(y^T y)`, returns `-H*g`
  - `optimize()` -- main loop: evaluate initial f/g, iterate with convergence check (`|g| < tol`), compute L-BFGS direction (steepest descent fallback if not descent), compute `maxAlpha` from displacement clamping and relaxation, Wolfe line search with `maxAlpha`, update history, return optimized `pointField`
  - `buildCharLength(mesh)` -- static; per-point characteristic length as `cbrt(min adjacent cell volume)`, used for displacement clamping
  - Constructor initializer order: `mesh_`, `constraints_`, `objective_(mesh, buildLayerMask)`, `directionMask_(buildDirectionMask)`, `lineSearch_(mesh, objective_, directionMask_, c1, c2, maxLineSearchIter)` -- order matters for reference validity (updated in Phase 4: `constraints_` before `objective_` for layer mask extraction)
  - Constructor parameters: `(mesh, maxIter=100, gradTol=1e-6, memoryDepth=10, constraints=nullptr, relaxation=1.0, maxDisplacementFraction=0.5, c1=1e-4, c2=0.9, maxLineSearchIter=20)` -- all configurable via dict
  - Additional members: `relaxation_` (global under-relaxation), `maxDisplacementFraction_` (per-point displacement limit), `charLength_` (per-point `cbrt(minCellVol)`)

- **`meshQualityReporter.H/C`**: Mesh quality statistics
  - `reportSphericity()` / `reportSphericity(points)` -- prints min/max/mean sphericity
  - `reportVolumes()` / `reportVolumes(points)` -- prints min/max volume, negative count
  - Accessor methods: `minSphericity()`, `maxSphericity()`, `minVolume()`, `negativeVolumeCount()` -- each with no-arg and pointField overloads

- **`sphericityOptimizeMesh.C`**: Full optimizer application driver with dict config
  - Creates `meshQualityReporter`, reports initial quality
  - Reads optional `system/sphericityOptimizeDict`: extracts optimizer parameters (`maxIterations`, `tolerance`, `memoryDepth`, `relaxation`, `maxDisplacementFraction`) and line search parameters (`c1`, `c2`, `maxIter`) with sensible defaults
  - Creates `lbfgsOptimizer` with all extracted parameters, calls `optimize()`
  - Calls `mesh.movePoints(optimizedPoints)` (single movePoints after optimization)
  - Increments time (`++runTime`), sets instance, writes optimized mesh to new time directory
  - Reports final quality

- **`testSphericity.C`**: Extended with 5 new tests (Tests 7-11)
  - Test 7: Direction mask -- verifies `(1,1,0)` for all 50 points on z-empty mesh
  - Test 8: Minimization gradient FD -- verifies `f = -meanSph` exactly and `g` matches FD of `-meanSph` with direction mask applied
  - Test 9: Line search -- verifies descent direction (`dg0 < 0`), `alpha > 0`, Armijo condition, positive volumes, objective decrease
  - Test 10: L-BFGS end-to-end -- verifies sphericity improves, no negative volumes, `iterations > 0`, z-coordinates frozen, min sphericity maintained
  - Test 11: Quality reporter -- verifies min/max sphericity and volume statistics match manual computation

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Description | Result |
|------|-------------|--------|
| 1-6 | Phase 1 FD gradient verification | All pass (unchanged) |
| 7 | Direction mask (2D empty patch) | Pass: all 50 points have mask (1,1,0) |
| 8 | Minimization gradient FD | Pass: analytical matches FD within 1e-6 |
| 9 | Wolfe line search | Pass: alpha > 0, Armijo satisfied, volumes positive |
| 10 | L-BFGS end-to-end optimization | Pass: sphericity improves, no negative volumes |
| 11 | Quality reporter consistency | Pass: accessors match manual computation |

**Optimization results on cavity mesh:**
- Mean sphericity: **0.652 -> 0.735** (+12.7%)
- Min sphericity: **0.470 -> 0.547** (+16.3%)
- Negative volumes: **0** throughout optimization
- Iterations: **50** (hard limit, not gradient convergence)
- Z-coordinates: frozen at original values (2D mesh)

### Phase 3: Constraints -- COMPLETE

Implemented and verified:

- **`constraintManager.H/C`**: Point classification and constraint enforcement
  - `constraintType` enum: `INTERIOR` (0), `BOUNDARY_SLIDE` (1), `FEATURE_EDGE` (2), `FEATURE_POINT` (3), `FIXED` (4)
  - Constructor takes `(const polyMesh&, const dictionary&)`, calls `classifyPoints()` then `buildSurfaceSearches()`
  - `classifyPoints(dict)` -- 5-step classification:
    1. Determine per-patch mode from dictionary: `empty` patches skipped, user `"fixed"` patches set to FIXED, rest default to BOUNDARY_SLIDE
    2. Mark each point from its patches (most restrictive wins: FIXED > BOUNDARY_SLIDE > INTERIOR)
    3. Feature edge detection: for each BOUNDARY_SLIDE point, iterate all pairs of adjacent non-empty boundary faces sharing an edge through that point; if face normals satisfy `(n1 & n2) < cos(featureAngle)`, count as feature edge
    4. Upgrade based on feature edge count: 1-2 edges → FEATURE_EDGE, >2 edges → FEATURE_POINT
    5. Compute area-weighted average surface normals for remaining BOUNDARY_SLIDE points
  - `buildSurfaceSearches()` -- per-patch `triSurface` + `triSurfaceSearch`:
    - Finds patches with BOUNDARY_SLIDE points
    - Triangulates each patch using fan triangulation of `localFaces`/`localPoints`
    - Creates `PtrList<triSurface>` and `PtrList<triSurfaceSearch>` (octree nearest-point)
    - Maps each BOUNDARY_SLIDE mesh point to its patch's search index via `pointSearchIndex_`
  - `projectVector(v, ptI)` -- per-point vector projection (private, used by gradient/direction projection):
    - INTERIOR: no-op
    - BOUNDARY_SLIDE: `v -= (v & n) * n` (remove normal component)
    - FEATURE_EDGE: `v = (v & e) * e` (project onto edge tangent)
    - FEATURE_POINT/FIXED: `v = Zero`
  - `projectGradient(g)` / `projectDirection(d)` -- apply `projectVector` to entire vectorField
  - `projectPoints(points)` -- snap points back to constraint surfaces after step:
    - BOUNDARY_SLIDE: `triSurfaceSearch::findNearest` with fallback to tangent-plane projection `delta - (delta & n) * n`
    - FEATURE_EDGE: project displacement onto edge direction `(delta & e) * e`
    - FEATURE_POINT/FIXED: reset to `originalPoints_`
  - `type(ptI)`, `surfaceNormal(ptI)`, `edgeDirection(ptI)`, `originalPoints()` -- accessors
  - `countType(t)` / `report()` -- classification statistics

- **`lbfgsOptimizer.H/C`**: Modified with constraint integration (3 injection points)
  - Added `const constraintManager* constraints_` member (optional, nullptr = unconstrained)
  - Constructor extended with `const constraintManager* constraints = nullptr` parameter
  - Injection point 1 (after `evaluate()`): `constraints_->projectGradient(g)` -- ensures gradient lies in feasible space before convergence check and L-BFGS direction computation
  - Injection point 2 (after `twoLoopRecursion()` + `applyMask()`): `constraints_->projectDirection(d)` -- ensures search direction respects constraints (also applied in steepest descent fallback)
  - Injection point 3 (after position update): `constraints_->projectPoints(x)` snaps points back, then `constraints_->projectGradient(gNew)` ensures new gradient is projected for consistent L-BFGS history
  - `s` vector uses actual displacement after snap-back: `s[k] = x[k] - xOld[k]` (not `alpha * d[k]`, which doesn't account for snap-back)

- **`sphericityOptimizeMesh.C`**: Updated to read constraints from dictionary
  - Reads optional `system/sphericityOptimizeDict` via `IOobject::MUST_READ_IF_MODIFIED` + `typeHeaderOk<IOdictionary>`
  - Creates `autoPtr<constraintManager>` if dict has `"constraints"` sub-dictionary
  - Calls `constraints->report()` to print classification summary
  - Passes `constraints.get()` (raw pointer, nullptr if no constraints) to `lbfgsOptimizer`

- **Build system**: Updated `Make/options` for all 3 components
  - Added `-I$(LIB_SRC)/surfMesh/lnInclude` to `EXE_INC` (for `triSurface.H`, `triSurfaceSearch.H`)
  - Added `-lsurfMesh` to `EXE_LIBS` (for `triSurface`, `triSurfaceSearch` symbols)
  - Added `constraints/constraintManager.C` to `libSphericity/Make/files`

- **`testSphericity.C`**: Extended with 4 new tests (Tests 12-15)
  - Test 12: Point classification -- verifies counts match expected values for cavity mesh (18 interior, 24 boundary-slide, 8 feature-edge, 0 feature-point, 0 fixed)
  - Test 13: Gradient projection -- tests INTERIOR gradient unchanged, BOUNDARY_SLIDE gradient has no normal component, FEATURE_EDGE gradient is along edge direction, FEATURE_POINT/FIXED gradient is zero; also tests idempotency (projecting twice == projecting once)
  - Test 14: Point snap-back -- perturbs BOUNDARY_SLIDE points by 0.001 along surface normal, calls `projectPoints`, verifies they return near original; verifies FEATURE_POINT/FIXED exactly at original
  - Test 15: Constrained optimization end-to-end -- runs optimizer with constraints, checks sphericity improved, no negative volumes, frozen points stayed fixed, feature edge points respected constraints, z-direction frozen

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Description | Result |
|------|-------------|--------|
| 1-6 | Phase 1 FD gradient verification | All pass (unchanged) |
| 7-11 | Phase 2 optimizer/reporter tests | All pass (unchanged) |
| 12 | Point classification counts | Pass: 18 interior, 24 slide, 8 feature-edge, 0 feature-point, 0 fixed |
| 13 | Gradient projection correctness | Pass: all constraint types project correctly, idempotent |
| 14 | Point snap-back after perturbation | Pass: slide points return near original, frozen points exact |
| 15 | Constrained optimization e2e | Pass: sphericity improves, constraints respected |

**Constrained optimization results on cavity mesh:**
- Mean sphericity: **0.652 -> 0.707** (+8.4%, vs 0.735 unconstrained)
- No negative volumes throughout optimization
- 2D corner classification: 1 feature edge in z-direction → FEATURE_EDGE → z-mask zeros edge component → effectively frozen (correct behavior)
- Feature angle threshold: `cos(30 * pi/180)` -- `degToRad()` not available as scalar function in v2406, use `angle * constant::mathematical::pi / 180.0`

### Phase 4: Layer Handling -- COMPLETE

Implemented and verified:

- **`volumeDeviationObjective.H/C`**: Per-point volume deviation and its gradient (Eq. 14-15)
  - `volumeDeviation(ptI)` / `volumeDeviation(ptI, points)` -- computes `V_dev(P) = (1/M) * sum(((Vi - Vbar) / Vbar)^2)` for cells surrounding point P; returns 0 if `M == 0` or `Vbar <= SMALL`
  - `dVolumeDeviation_dPoint(ptI)` / `dVolumeDeviation_dPoint(ptI, points)` -- full derivative with two terms:
    - Term 1 (paper Eq. 15): `(2/(M*Vbar^2)) * sum((Vi - Vbar) * dVi/dP)` -- treats Vbar as constant
    - Term 2 (correction): `- (2 * V_dev / Vbar) * dVbar/dP` -- accounts for Vbar depending on P
    - The correction is proportional to `V_dev` and vanishes for uniform volumes; omitting it causes FD test failures
  - Uses `cellGeometry::cellVolume` and `cellGeometry::dCellVolume_dPoint` for volume and derivative computation

- **`compositeObjective.H/C`**: Blended sphericity + volume deviation gradient (Eq. 16-17)
  - Two constructors: `compositeObjective(mesh)` (no layers, pure sphericity) and `compositeObjective(mesh, isLayerPoint)` (with layer mask)
  - `meanSphericity()` / `meanSphericity(points)` -- delegates to `sphericityObjective` (line search scalar objective is always `-meanSphericity`, volume deviation only affects gradient direction)
  - `gradient()` / `gradient(points)` -- for non-layer points: returns sphericity gradient (Eq. 2); for layer points: applies composite formula `grad[ptI] * (1 - V_dev) - avgSph * dV_dev/dP` (Eq. 17), where `avgSph = (1/M) * sum(cellSphericity)` for surrounding cells
  - `sphericity()` / `volumeDeviation()` -- const accessors to sub-objectives
  - `hasLayerPoints()` -- early-exit flag (skips blending loop if no layer points)
  - Members: `sphericityObjective sphObj_`, `volumeDeviationObjective vdevObj_`, `boolList isLayerPoint_`, `bool hasLayers_`

- **`constraintManager.H/C`**: Extended with `LAYER_CELL` constraint type
  - Added `LAYER_CELL = 5` to `constraintType` enum
  - Added `vectorField layerNormal_` -- unit wall-normal direction per LAYER_CELL point
  - `detectLayerCells(dict)` -- 4-step layer detection (called between `classifyPoints` and `buildSurfaceSearches`):
    1. Identify wall faces: non-empty patches containing BOUNDARY_SLIDE, FEATURE_EDGE, or FEATURE_POINT mesh points
    2. Mark wall-adjacent cells: compute aspect ratio `AR = A_wall^(3/2) / V`; cells with `AR > threshold` become layer level 0; wall normal from face `areaNormal`
    3. Propagate through stacked cells: iterate internal faces; if neighbor is layer cell and this cell's AR exceeds threshold, mark with `level = neighborLevel + 1` and inherit wall normal
    4. Classify INTERIOR points adjacent to any layer cell as `LAYER_CELL`; wall normal is area-weighted average of surrounding layer-cell normals, normalized to unit length
  - `projectVector` extended: `LAYER_CELL` case removes wall-normal component: `v -= (v & n) * n`
  - `projectPoints` extended: `LAYER_CELL` case projects displacement to tangent plane: `points[ptI] = originalPoints_[ptI] + delta - (delta & n) * n`
  - `layerPointMask()` -- returns `boolList` with `true` for LAYER_CELL points (used by `compositeObjective` and `lbfgsOptimizer::buildLayerMask`)
  - `report()` extended to print LAYER_CELL count

- **`wolfeLineSearch.H/C`**: Changed objective type from `sphericityObjective&` to `compositeObjective&`
  - `evaluate()` calls `objective_.meanSphericity(points)` and `objective_.gradient(points)` -- compositeObjective provides both interfaces, blending the gradient for layer points transparently
  - No other logic changes; Wolfe conditions and volume safeguard unchanged

- **`lbfgsOptimizer.H/C`**: Modified for compositeObjective and layer mask propagation
  - Changed `sphericityObjective objective_` to `compositeObjective objective_`
  - Reordered member declarations: `constraints_` declared before `objective_` (initialization order: layer mask extraction from constraintManager must happen before compositeObjective construction)
  - Constructor initializer order: `mesh_`, `constraints_(constraints)`, `objective_(mesh, buildLayerMask(mesh, constraints))`, `directionMask_`, `lineSearch_`
  - `buildLayerMask(mesh, constraints)` -- static helper: if constraints is non-null, returns `constraints->layerPointMask()`; otherwise returns `boolList(nPoints, false)`

- **`testSphericity.C`**: Extended with 4 new tests (Tests 16-19); Tests 8-9 updated to use `compositeObjective` for `wolfeLineSearch` constructor
  - Test 16: Volume deviation gradient FD -- verifies `dV_dev/dP` matches central-difference of `V_dev` for all 50 points; 42 pass, 8 skipped (near-zero for points with 0 cells)
  - Test 17: Composite gradient FD -- marks first 9 interior points as artificial "layer"; for layer points, FD of `avgSph * (1 - V_dev)` matches analytical; for non-layer points, gradient matches pure sphericityObjective
  - Test 18: Layer cell detection -- high threshold (4.0) → 0 layer cells (cavity AR ≈ 0.63); low threshold (0.0) → 18 layer cells (all interior); verifies layer-from-interior only, unit normals, normal component removal, projection idempotency
  - Test 19: Layer-constrained optimization -- threshold 0.0, verifies sphericity maintained/improved, no negative volumes, wall-normal displacement ~0 for all 18 layer points, feature/fixed points frozen, z-direction frozen

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Description | Result |
|------|-------------|--------|
| 1-6 | Phase 1 FD gradient verification | All pass (unchanged) |
| 7-11 | Phase 2 optimizer/reporter tests | All pass (unchanged) |
| 12-15 | Phase 3 constraint tests | All pass (unchanged) |
| 16 | Volume deviation gradient FD (Eq. 14-15) | Pass: 42 passed, 8 skipped (near-zero) |
| 17 | Composite gradient FD (Eq. 16-17) | Pass: 50 passed, 0 failed |
| 18 | Layer cell detection and projection | Pass: 7 checks passed |
| 19 | Layer-constrained optimization e2e | Pass: 5 checks passed |

**Layer-constrained optimization results on cavity mesh (threshold 0.0):**
- Point classification: 0 interior, 24 boundary-slide, 8 feature-edge, 0 feature-point, 0 fixed, **18 layer-cell**
- Mean sphericity: **0.652 -> 0.662** (+1.5%, vs 0.707 constrained-no-layers, 0.735 unconstrained)
- Iterations: **16** (line search failed at iter 16 -- limited tangential freedom with all interior points as layer)
- No negative volumes throughout optimization
- Wall-normal displacement: **~0** for all 18 layer points (verified < 1e-6)

### Robustness Improvements -- COMPLETE

Added safeguards to prevent the optimizer from overshooting and degrading standard mesh quality metrics.

**Problem:** Without displacement limits, the optimizer could take aggressively large steps that improved sphericity but degraded non-orthogonality, skewness, and created inverted face pyramids. The intentionally-bad cavity mesh went from 1 inverted face to 7 after unconstrained optimization.

**Three safeguards implemented:**

1. **Pyramid check** (`wolfeLineSearch::countNegativePyramids`)
   - Counts faces with inverted pyramids (where `(faceCentre - cellCentre) & areaNormal <= 0`)
   - Accounts for owner/neighbour face orientation: boundary faces always owned, internal faces check `faceNeighbour` to determine sign
   - Uses OpenFOAM's `face::centre()` and `face::areaNormal()` (safe for quality checks, not gradient computation)
   - Line search counts initial bad pyramids, rejects any trial step that **increases** the count (allows mesh to start with existing inversions)

2. **Displacement clamping** (`lbfgsOptimizer::buildCharLength` + per-iteration maxAlpha)
   - Per-point characteristic length: `charLen[ptI] = cbrt(min volume of adjacent cells)`
   - Before each line search, computes: `maxAlpha = min(relaxation, min_over_points(maxDisplacementFraction * charLen[k] / |d[k]|))`
   - Ensures no single point moves more than `maxDisplacementFraction * cbrt(minCellVol)` per iteration
   - Default `maxDisplacementFraction = 0.5`; for aggressive meshes, reduce to 0.1--0.3

3. **Under-relaxation** (`relaxation_` parameter)
   - Global multiplier that caps `maxAlpha`: `maxAlpha = min(relaxation, displacement_limit)`
   - Default `relaxation = 1.0` (no effect); values < 1 provide additional conservatism
   - Equivalent to scaling the entire search direction by at most `relaxation`

4. **Dictionary configuration** (`system/sphericityOptimizeDict` → `optimizer` sub-dictionary)
   - All optimizer and line search parameters now readable from dict with sensible defaults
   - `sphericityOptimizeMesh.C` reads: `maxIterations`, `tolerance`, `memoryDepth`, `relaxation`, `maxDisplacementFraction`, `c1`, `c2`, `maxIter`
   - Enables tuning without recompilation

- **`testSphericity.C`**: Extended with 2 new tests (Tests 20-21)
  - Test 20: Displacement clamping -- runs optimizer with `relaxation=0.3`, `maxDisplacementFraction=0.1` for 5 iterations; verifies displacement within bounds, all volumes positive, pyramid count not increased, sphericity maintained
  - Test 21: Pyramid count validation -- verifies count on original mesh, verifies distortion (moving interior point by 0.5) increases count or creates negative volumes, verifies count is deterministic

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Description | Result |
|------|-------------|--------|
| 1-6 | Phase 1 FD gradient verification | All pass (unchanged) |
| 7-11 | Phase 2 optimizer/reporter tests | All pass (unchanged) |
| 12-15 | Phase 3 constraint tests | All pass (unchanged) |
| 16-19 | Phase 4 layer tests | All pass (unchanged) |
| 20 | Displacement clamping verification | Pass: 4 checks passed |
| 21 | Pyramid count validation | Pass: 3 checks passed |

**Robustness optimization results on cavity mesh (with constraints, relaxation=0.5, maxDisplacementFraction=0.3):**

| Metric | Before | After | Change |
|--------|--------|-------|--------|
| Max non-orthogonality | 103.1 | **77.0** | -25% |
| Inverted face pyramids | 1 | **0** | Fixed |
| Max skewness | 2.75 | **1.94** | -29% |
| checkMesh result | Failed 2 checks | **Mesh OK** | All pass |
| Mean sphericity | 0.652 | **0.669** | +2.5% |
| Min sphericity | 0.470 | **0.509** | +8.3% |
| Min volume | 3.55e-7 | **7.08e-7** | +2x |
| Iterations | -- | **9** | Line search failure at iter 9 |

The sphericity improvement is more modest than unconstrained (+2.5% vs +12.7%), but all standard mesh quality metrics improve or stay neutral. The optimizer no longer creates inverted faces or degrades non-orthogonality.

### Parameter Tuning -- Cavity Mesh (4x4, 16 cells, 2D)

Systematic parameter sweep (40+ runs) on the intentionally-bad cavity mesh to find the optimal configuration. All runs use fixed boundaries (`movingWall` and `fixedWalls` both `type fixed`), `featureAngle 60`, `detectLayers false`, `maxIterations 200`, `tolerance 1e-8`.

**Baseline (initial mesh):** max non-ortho 103.1, max skewness 2.75, 1 inverted face pyramid, checkMesh fails.

#### Sweep 1: Relaxation (c2=0.9, frac=0.5)

| relaxation | non-ortho | skewness | pyramids | sphericity | iters | checkMesh |
|------------|-----------|----------|----------|------------|-------|-----------|
| 0.3        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 0.5        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 1.0        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 2.0        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |

**Finding:** Relaxation has no effect when `maxDisplacementFraction` is the binding constraint. The displacement limit (frac=0.5) limits alpha before relaxation kicks in.

#### Sweep 2: maxDisplacementFraction (relaxation=1.0, c2=0.9)

| frac | non-ortho | skewness | pyramids | sphericity | iters |
|------|-----------|----------|----------|------------|-------|
| 0.1  | 86.2      | 2.36     | 0        | 0.659      | 5     |
| 0.3  | 81.3      | 2.15     | 0        | 0.664      | 6     |
| 0.5  | 77.0      | 1.94     | 0        | 0.669      | 9     |
| 0.9  | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 1.0  | 69.2      | 1.81     | 0        | 0.676      | 14    |

**Finding:** Higher frac allows more progress per iteration. frac=0.9 gives best quality. frac>0.9 shows diminishing returns.

#### Sweep 3: featureAngle (relaxation=1.0, frac=0.9, c2=0.9)

| featureAngle | non-ortho | skewness | pyramids | sphericity | iters |
|--------------|-----------|----------|----------|------------|-------|
| 30           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 60           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 90           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 120          | 69.2      | 1.81     | 0        | 0.675      | 14    |

**Finding:** featureAngle has no effect on this mesh — all 8 corner points are frozen by the 2D z-mask regardless of feature angle threshold.

#### Sweep 4: Boundary Type (relaxation=1.0, frac=0.9, c2=0.9)

| Boundary config          | non-ortho | skewness | pyramids | sphericity | iters |
|--------------------------|-----------|----------|----------|------------|-------|
| Both fixed               | 69.2      | 1.81     | 0        | 0.675      | 14    |
| movingWall slide         | 75.1      | 3.38     | 0        | 0.691      | 27    |
| No constraints at all    | 65.5      | 3.23     | 0        | 0.714      | 17    |

**Finding:** Fixed boundaries are essential for skewness. Sliding boundaries allow higher sphericity but dramatically worsen skewness (1.81 → 3.38). For this cavity mesh, `type fixed` on all patches gives the best overall quality.

#### Sweep 5: Wolfe c2 (relaxation=1.0, frac=0.9, fixed boundaries)

| c2  | non-ortho | skewness | pyramids | sphericity | iters |
|-----|-----------|----------|----------|------------|-------|
| 0.1 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.2 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.3 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 0.5 | 65.8      | 2.05     | 0        | 0.688      | 48    |
| 0.9 | 69.2      | 1.81     | 0        | 0.675      | 14    |

**Finding:** c2 is the most impactful parameter. Lowering c2 from 0.9 to <=0.5 forces shorter, safer Armijo-only steps. Result: non-ortho drops from 69.2 to 65.8 (-5%), sphericity increases from 0.675 to 0.688 (+1.9%). The tradeoff: more iterations needed (14 → 48-68) since each step is shorter.

#### Sweep 6: c2=0.4 + frac combinations

| frac | c2  | non-ortho | skewness | pyramids | sphericity | iters |
|------|-----|-----------|----------|----------|------------|-------|
| 0.5  | 0.4 | 72.0      | 2.03     | 0        | 0.678      | 17    |
| 0.7  | 0.4 | 67.7      | 1.91     | 0        | 0.685      | 32    |
| 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 0.9  | 0.3 | 65.8      | 2.05     | 0        | 0.688      | 68    |

**Finding:** Low c2 and high frac complement each other — low c2 forces conservative step acceptance, high frac allows the optimizer to reach further before displacement clamping kicks in.

#### Sweep 7: relaxation at c2=0.4

| relaxation | frac | c2  | non-ortho | skewness | pyramids | sphericity | iters |
|------------|------|-----|-----------|----------|----------|------------|-------|
| 0.5        | 0.9  | 0.4 | 68.6      | 2.02     | 0        | 0.683      | 27    |
| 1.0        | 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 2.0        | 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |

**Finding:** relaxation=0.5 slightly limits progress; relaxation>=1.0 lets displacement clamping be the binding constraint (better).

#### Sweep 8: memoryDepth (relaxation=1.0, frac=0.9, c2=0.3)

| memoryDepth | non-ortho | skewness | pyramids | sphericity | iters |
|-------------|-----------|----------|----------|------------|-------|
| 3           | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 5           | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 10          | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 20          | 65.8      | 2.05     | 0        | 0.688      | 68    |

**Finding:** memoryDepth has no effect on this small mesh (50 points). On larger meshes, depth=5 is recommended (per paper) to balance memory vs convergence quality.

#### Optimal Configuration (Cavity Mesh)

```
optimizer
{
    maxIterations       200;
    tolerance           1e-8;
    memoryDepth         5;
    relaxation          1.0;
    maxDisplacementFraction 0.9;

    lineSearch
    {
        c1              1e-4;
        c2              0.3;
        maxIter         50;
    }
}

constraints
{
    featureAngle    60;
    detectLayers    false;

    patches
    {
        movingWall   { type fixed; }
        fixedWalls   { type fixed; }
    }
}
```

**Optimal results:**

| Metric | Before | After | Change |
|--------|--------|-------|--------|
| Max non-orthogonality | 103.1 | **65.8** | -36% |
| Max skewness | 2.75 | **2.05** | -25% |
| Inverted face pyramids | 1 | **0** | Fixed |
| checkMesh result | Failed 2 checks | **Mesh OK** | All pass |
| Mean sphericity | 0.652 | **0.688** | +5.5% |
| Min sphericity | 0.470 | **0.518** | +10.2% |
| Iterations | -- | **68** | Converged |

#### Key Takeaways

1. **c2 is the most impactful parameter.** Lowering from 0.9 (textbook default) to 0.3 improves non-ortho by 5% and sphericity by 2%. The trade-off is more iterations (14 → 68) since each step is shorter and more conservative.

2. **maxDisplacementFraction should be aggressive (0.9)** when c2 is low. Low c2 already limits step acceptance; adding tight displacement clamping is doubly conservative and hurts convergence.

3. **relaxation >= 1.0** when displacement clamping is active. The clamping already provides per-point safety; relaxation < 1 provides redundant global limiting.

4. **Fixed boundaries are critical for skewness.** On the cavity mesh, sliding boundaries improve sphericity (+2.3%) but double skewness (1.81 → 3.38). Use `type fixed` for boundaries where geometry must be preserved exactly.

5. **featureAngle and memoryDepth are insensitive** on this small 2D mesh. Both may matter more on larger 3D meshes with complex feature topology.

6. **The three safeguards complement each other:**
   - Low c2 → conservative step acceptance (quality)
   - High frac → generous displacement budget (convergence)
   - Pyramid check → hard reject of topology-degrading steps (safety)

### Phase 5: Parallelism -- COMPLETE

Implemented MPI parallel support using OpenFOAM's built-in `syncTools` and `Pstream` infrastructure. Design principle: sync inside each class so each returns globally-correct values; `syncTools::syncPointList` and `Foam::reduce` are no-ops in serial, so zero serial performance overhead.

**Core problem solved:** `mesh_.pointCells()` returns only LOCAL cells per rank, so processor boundary points got incomplete gradient sums and wrong M counts. Additionally, scalar reductions (dot products, mean sphericity, volume checks) were local-only.

Implemented and verified:

- **`constraintManager.C`**: Parallel-safe point classification and constraint sync
  - Added `#include "processorPolyPatch.H"` and `#include "syncTools.H"`
  - `classifyPoints()` -- skip `processorPolyPatch` in Step 1 (patch mode determination), prevents processor boundary points from being wrongly classified as `BOUNDARY_SLIDE`
  - `classifyPoints()` Step 6 (new) -- three sync calls after local classification:
    - `syncTools::syncPointList(mesh_, pointType_, maxEqOp<label>(), label(INTERIOR))` -- most restrictive type wins across ranks (FIXED > FEATURE_POINT > FEATURE_EDGE > BOUNDARY_SLIDE > INTERIOR)
    - `syncTools::syncPointList(mesh_, surfaceNormal_, plusEqOp<vector>(), vector(Zero))` -- area-weighted sum of normals from all ranks, then renormalize per BOUNDARY_SLIDE point
    - `syncTools::syncPointList(mesh_, edgeDirection_, plusEqOp<vector>(), vector(Zero))` -- sum edge directions from all ranks, then renormalize per FEATURE_EDGE point
  - `detectLayerCells()` -- skip `processorPolyPatch` in wall face identification (Step 1). After Step 4 (local layer classification):
    - `syncTools::syncPointList(mesh_, layerNormal_, plusEqOp<vector>(), vector(Zero))` -- propagate layer normals across ranks
    - Reclassify `INTERIOR→LAYER_CELL` where remote rank contributed layer info (`mag(layerNormal_) > SMALL`)
    - Renormalize ALL `LAYER_CELL` points (not just newly classified -- locally-classified points get normals doubled by additive sync)
  - `buildSurfaceSearches()` -- skip `processorPolyPatch` to prevent triangulation of processor boundary faces

- **`sphericityObjective.C`**: Globally-correct gradient via accumulate-sync-divide
  - Added `#include "syncTools.H"` and `#include "PstreamReduceOps.H"`
  - `meanSphericity(points)` -- global reduce: `Foam::reduce(total, sumOp<scalar>())` and `Foam::reduce(globalNCells, sumOp<label>())`, then divide by global cell count
  - `gradient(points)` -- restructured to accumulate-sync-divide pattern (canonical OpenFOAM pattern, cf. `motionSmootherAlgoTemplates.C`):
    - Local accumulation: each rank accumulates raw `gradSum` (no division by M) and `pointCellCount` for local cells
    - Sync: `syncTools::syncPointList(mesh_, gradSum, plusEqOp<vector>(), vector(Zero))` and `syncTools::syncPointList(mesh_, pointCellCount, plusEqOp<label>(), label(0))`
    - Global division: `grad[ptI] = gradSum[ptI] / max(scalar(pointCellCount[ptI]), SMALL)` using globally-correct M per point

- **`volumeDeviationObjective.H/C`**: Two new batch parallel methods (existing per-point methods unchanged for serial FD tests)
  - Added `#include "syncTools.H"` and `#include "PstreamReduceOps.H"`
  - `allVolumeDeviations(points)` -- batch V_dev computation for all points:
    - Accumulate 3 quantities per point: `sumVi` (sum of cell volumes), `sumVi2` (sum of squared volumes), `countM` (cell count)
    - Three `syncTools::syncPointList(plusEqOp)` calls to sync all quantities
    - Compute per-point: `Vbar = sumVi/M`, `V_dev = sumVi2/(M*Vbar^2) - 1`
    - Math: `(1/M)*sum((Vi-Vbar)^2)/Vbar^2 = sum(Vi^2)/(M*Vbar^2) - 1`
  - `allDVolumeDeviation_dPoint(points)` -- batch dV_dev/dP for all points:
    - Accumulate 5 quantities per point: `sumVi`, `sumVi2`, `sumDVi` (sum of volume derivatives), `sumViDVi` (sum of Vi*dVi), `countM`
    - Five `syncTools::syncPointList(plusEqOp)` calls
    - Compute: `term1 = (2/(M*Vbar^2)) * (sumViDVi - Vbar*sumDVi)`, `term2 = (2*V_dev/Vbar) * (sumDVi/M)`, `result = term1 - term2`
    - Math: `sum((Vi-Vbar)*dVi) = sum(Vi*dVi) - Vbar*sum(dVi)` — both are syncable raw sums

- **`compositeObjective.C`**: Parallel-safe gradient blending for layer cells
  - Added `#include "syncTools.H"` and `#include "PstreamReduceOps.H"`
  - `gradient(points)` -- for layer cell composite gradient (Eq. 17):
    - Accumulate `sphSum` and `sphCount` per point from local cells, then sync both via `syncTools::syncPointList(plusEqOp)`, then compute `avgSph = sphSum/sphCount`
    - Call batch `vdevObj_.allVolumeDeviations(points)` and `vdevObj_.allDVolumeDeviation_dPoint(points)` (which have built-in sync)
    - Apply Eq. 17: `grad[ptI] = grad[ptI] * (1 - vdev) - avgSph * dvdev`

- **`wolfeLineSearch.H/C`**: Weighted dot products and global reductions
  - Added `#include "syncTools.H"` and `#include "PstreamReduceOps.H"`
  - New member: `const scalarField& pointWeight_` -- per-point weight for shared processor boundary points (weight = 1/N where N = number of ranks sharing point)
  - Constructor extended with `const scalarField& pointWeight` parameter, stored as member
  - `vDot(a, b, pointWeight)` -- updated static method: if `pointWeight.size() > 0`, computes `sum(weight[i] * (a[i] & b[i]))`, otherwise `sum(a[i] & b[i])`; always followed by `Foam::reduce(result, sumOp<scalar>())` for global sum
  - `evaluate(points, f, g)` -- uses global nCells via `Foam::reduce(globalNCells, sumOp<label>())` and global M per point via `syncTools::syncPointList(mesh_, globalM, plusEqOp<label>(), label(0))`
  - `allVolumesPositive(points)` -- uses `returnReduceAnd(localResult)` for global boolean AND
  - `countNegativePyramids(points)` -- uses `Foam::reduce(count, sumOp<label>())` for global count
  - `search()` -- all `vDot` calls pass `pointWeight_` for consistent weighted dot products in Wolfe conditions

- **`lbfgsOptimizer.H/C`**: Point weights, synced static helpers, global maxAlpha
  - Added `#include "syncTools.H"` and `#include "PstreamReduceOps.H"`
  - New member: `scalarField pointWeight_` -- declared between `directionMask_` and `lineSearch_`
  - New static method `buildPointWeight(mesh)` -- sets all weights to 1.0, `syncTools::syncPointList(mesh, weight, plusEqOp<scalar>(), scalar(0))`, then inverts: `weight[ptI] = 1.0 / max(weight[ptI], SMALL)`. Shared points get weight `1/N`.
  - Constructor: initializes `pointWeight_(buildPointWeight(mesh))`, passes to `wolfeLineSearch` constructor
  - `buildDirectionMask(mesh)` -- added sync after local loop: `syncTools::syncPointList(mesh, mask, minEqOp<vector>(), vector(1, 1, 1))`. Component-wise min ensures zero propagates from any rank that sees an empty patch.
  - `buildCharLength(mesh)` -- added sync after local loop: `syncTools::syncPointList(mesh, charLen, minEqOp<scalar>(), GREAT)`. Smallest cell volume governs displacement clamping for shared points.
  - `pushHistory(s, y)` -- `vDot` calls pass `pointWeight_` for consistent s^T*y and y^T*y
  - `twoLoopRecursion(g)` -- all `vDot` calls pass `pointWeight_` for consistent alpha/beta computation
  - `optimize()` -- convergence check uses `sqrt(vDot(g, g, pointWeight_))` for globally-consistent gradient norm; `maxAlpha` reduced via `Foam::reduce(maxAlpha, minOp<scalar>())` (most conservative limit across all ranks)

- **`meshQualityReporter.C`**: Global reductions on all report functions and accessors
  - Added `#include "PstreamReduceOps.H"`
  - `reportSphericity(points)` -- `Foam::reduce` for `minSph` (minOp), `maxSph` (maxOp), `sumSph` (sumOp), `globalNCells` (sumOp)
  - `reportVolumes(points)` -- `Foam::reduce` for `minVol` (minOp), `maxVol` (maxOp), `negCount` (sumOp)
  - `minSphericity(points)` -- `Foam::reduce(result, minOp<scalar>())`
  - `maxSphericity(points)` -- `Foam::reduce(result, maxOp<scalar>())`
  - `minVolume(points)` -- `Foam::reduce(result, minOp<scalar>())`
  - `negativeVolumeCount(points)` -- `Foam::reduce(count, sumOp<label>())`

- **`sphericityOptimizeMesh.C`**: Global cell count
  - Added `#include "PstreamReduceOps.H"`
  - Cell count output uses `returnReduce(mesh.nCells(), sumOp<label>())`

- **`testSphericity.C`**: Extended with 3 parallel tests (Tests 22-24)
  - Added `#include "PstreamReduceOps.H"`
  - Updated all 4 `wolfeLineSearch` constructor calls to include `buildPointWeight(mesh)` parameter
  - Tests 22-24 guarded by `Pstream::parRun()` (skipped in serial with message)
  - Test 22: Parallel gradient sync -- verifies `meanSphericity` identical on all ranks (via `maxOp`/`minOp` comparison), gradient has nonzero entries globally
  - Test 23: Parallel optimization end-to-end -- runs optimizer in parallel, verifies sphericity improved, all volumes positive globally (`returnReduceAnd`), final mean sphericity consistent across ranks
  - Test 24: Parallel vDot consistency -- builds `pointWeight` via `buildPointWeight`, calls `vDot(grad, grad, pw)`, verifies result identical on all ranks (via `maxOp`/`minOp` comparison) and positive

- **`test_cases/cavity/system/decomposeParDict`**: 2 subdomains, `simple` method, `n (2 1 1)`

**Test results on cavity mesh (50 points, 16 cells):**

| Test | Description | Result |
|------|-------------|--------|
| 1-6 | Phase 1 FD gradient verification | All pass (unchanged) |
| 7-11 | Phase 2 optimizer/reporter tests | All pass (unchanged) |
| 12-15 | Phase 3 constraint tests | All pass (unchanged) |
| 16-19 | Phase 4 layer tests | All pass (unchanged) |
| 20-21 | Robustness tests | All pass (unchanged) |
| 22 | Parallel gradient sync | Pass: meanSphericity consistent across ranks, gradient nonzero |
| 23 | Parallel optimization e2e | Pass: sphericity improved, no neg volumes, consistent across ranks |
| 24 | Parallel vDot consistency | Pass: same value on all ranks, positive |

**Serial vs Parallel comparison (cavity mesh, 2 ranks, fixed boundaries):**

| Metric | Serial | Parallel | Match |
|--------|--------|----------|-------|
| Final mean sphericity | 0.848787 | 0.848787 | Exact |
| Final min sphericity | 0.80244 | 0.80244 | Exact |
| Final max sphericity | 0.87158 | 0.87158 | Exact |
| Min volume | 2.196e-6 | 2.196e-6 | Exact |
| Max non-orthogonality | 30.5 | 30.5 | Exact |
| Max skewness | 1.30 | 1.30 | Exact |
| checkMesh | Mesh OK | Mesh OK | Both pass |
| Iterations | 56 | 49 | Minor difference (FP reduction order) |

**Parallel strategy summary:**
- **Three-tier approach**: (1) accumulate-sync-divide for point gradients, (2) batch computation with built-in sync for volume deviation, (3) weighted dot products with global reduce for L-BFGS
- **Sync operators by data type**: `maxEqOp<label>` for constraint types (most restrictive wins), `plusEqOp` for accumulated sums (gradients, normals, cell counts), `minEqOp` for conservative limits (direction mask, char length, maxAlpha)
- **Point weight = 1/N**: prevents double-counting shared processor boundary points in `vDot`. Built once in `lbfgsOptimizer` constructor, passed to `wolfeLineSearch`, used in all dot products.
- **FD tests are serial-only**: perturbation on one rank doesn't propagate to other ranks, making FD approximation incorrect. Parallel tests verify consistency/convergence instead.
- **`reconstructPar` fails on optimizer output**: no `pointProcAddressing` in optimized mesh time directory. Use `mpirun checkMesh -parallel` to verify parallel results.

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

8. **Eq. 2 gradient vs. mean sphericity gradient.** `G_P = (1/M) * sum(dSph_n/dP)` is the paper's optimization gradient, NOT `d(meanSph)/dP`. The relationship is: `d(meanSph)/dP = G_P * M / nCells`. FD tests must account for this.

9. **FD tests need absolute tolerance** (~1e-8) for near-zero values. Relative tolerance alone causes false failures when both analytical and numerical values are in the floating-point noise floor.

10. **Do NOT store `mesh.pointCells()` as a member reference.** `pointCells()` is demand-driven data that gets invalidated by `fvMesh::movePoints()`. Always access via `mesh_.pointCells()` directly when needed. Same applies to other demand-driven topology data.

11. **`face::areaNormal()` is safe for direction detection** (e.g., finding the empty-patch normal direction) but NOT for gradient computation. The restriction in note 2 applies only to gradient/derivative calculations.

12. **Test case cleanup.** After running `sphericityOptimizeMesh`, the test case contains optimized mesh data. Before re-running tests: `rm -rf 0.005 && cp -r constant/polyMesh_intentionally_bad constant/polyMesh`. The optimizer writes to the `deltaT` time directory (default 0.005), not `0` or `1`.

13. **`degToRad()` is not a scalar function in v2406.** It only exists for Field operations. Use `angle * constant::mathematical::pi / 180.0` with `#include "mathematicalConstants.H"`.

14. **`-lsurfMesh` required for `triSurface`/`triSurfaceSearch`.** Add `-I$(LIB_SRC)/surfMesh/lnInclude` and `-lsurfMesh` to `Make/options` for any component using surface search.

15. **L-BFGS `s` vector must use actual displacement after snap-back**, not `alpha * d`. Save `xOld` before update, compute `s = x - xOld` after `projectPoints`. This ensures the Hessian approximation reflects the true step taken.

16. **Feature edge detection for 2D mesh corners.** A 2D cavity corner has only 1 feature edge (in the z-direction). Classified as FEATURE_EDGE with `edgeDirection = (0,0,1)`. The z-direction mask then zeros this component, making the gradient zero -- effectively frozen. This is correct behavior.

17. **Constraint projection order matters.** In the optimizer loop: (1) project gradient after evaluate, (2) project direction after L-BFGS two-loop, (3) project points after step, (4) project new gradient for consistent history. Skipping any step causes constraint violation or L-BFGS instability.

18. **`polyMesh::faceNeighbour()` not `polyMesh::neighbour()`.** The `neighbour_` member is private. Use `mesh_.faceNeighbour()[fI]` for layer propagation through internal faces.

19. **V_dev derivative correction term is NOT zero.** Paper Eq. 15 treats Vbar as independent of P. The full derivative includes `-2 * V_dev * dVbar/dP / Vbar`. This correction is proportional to V_dev (vanishes for uniform volumes) but is needed for FD tests to pass.

20. **Constructor member order: `constraints_` before `objective_` in `lbfgsOptimizer`.** The `compositeObjective` constructor needs the layer mask from `constraintManager::layerPointMask()`. Since C++ initializes members in declaration order, `constraints_` must be declared (and initialized) before `objective_`.

21. **Composite gradient is a regularizer, not a scalar objective.** The Wolfe line search scalar objective remains `-meanSphericity`. The compositeObjective blends volume deviation only into the gradient direction (Eq. 17). This prevents layer cells from moving in the wall-normal direction while still optimizing sphericity.

22. **Layer detection threshold for testing.** The 2D cavity mesh has AR ≈ 0.63 for wall-adjacent cells (no actual layers). Use `layerAspectRatioThreshold = 0.0` to force layer detection for testing; `threshold = 4.0` correctly yields 0 layer cells.

23. **Use `countNegativePyramids`, not `allPyramidsPositive`.** The intentionally-bad mesh starts with inverted pyramids. A boolean check would prevent any line search step from succeeding. Instead, count inversions and reject steps that increase the count.

24. **`face::centre()` and `face::areaNormal()` are safe for pyramid quality checks.** The restriction on these functions (note 2) applies only to gradient/derivative computation. For checking pyramid orientation (quality metric, not optimization), OpenFOAM's decomposition is fine.

25. **Pyramid sign for boundary faces.** Boundary faces are always owned by the adjacent cell, so the face normal points outward and no sign flip is needed. Only internal faces need the `faceNeighbour` check: if `faceNeighbour[fI] == cellI`, flip the sign.

26. **Displacement clamping uses global min maxAlpha.** The `maxAlpha` passed to line search is the minimum across all points of `maxDisplacementFraction * charLen[k] / |d[k]|`, further capped by `relaxation`. This is conservative (one very small cell caps the entire step) but prevents any single cell from being distorted.

27. **Test case cleanup after robustness optimizer.** The optimizer writes to `deltaT` time directory (e.g., `0.005`), not `0` or `1`. Before re-running: `rm -rf 0.005 && cp -r constant/polyMesh_intentionally_bad constant/polyMesh`.

28. **Wolfe c2 parameter is the most impactful tuning knob.** The textbook default c2=0.9 accepts steps with nearly flat slope, allowing large aggressive steps. Lowering to c2=0.3 forces the line search to only accept steps with significant curvature improvement, producing shorter, safer steps that preserve mesh quality. Trade-off: more iterations (14 → 68 on cavity mesh). Always tune c2 first.

29. **Fixed boundaries preserve skewness better than sliding boundaries.** On the cavity mesh, changing from `type fixed` to `type slide` improved sphericity (+2.3%) but nearly doubled skewness (1.81 → 3.38). For meshes where boundary shape must be preserved exactly, use `type fixed`.

30. **Low c2 and high maxDisplacementFraction complement each other.** Low c2 limits step acceptance (quality safeguard), while high frac allows the optimizer to search a wider displacement range before clamping. Together they give both safety and convergence.

31. **Processor patches must be skipped in constraint classification.** `processorPolyPatch` is NOT `emptyPolyPatch`, so without explicit skip, processor boundary points get wrongly classified as `BOUNDARY_SLIDE`. Add `isA<processorPolyPatch>` checks alongside `isA<emptyPolyPatch>` in `classifyPoints`, `detectLayerCells`, and `buildSurfaceSearches`.

32. **Point weight for parallel dot products.** Shared processor boundary points hold the complete synced value on each rank. Without weights, `vDot` double-counts them. Weight = `1/N` where N = number of ranks sharing the point. Built by: `set all to 1.0, syncPointList(plusEqOp), invert`.

33. **Accumulate-sync-divide pattern for gradients.** Do NOT divide by M locally then sync. Instead: accumulate raw `gradSum` and `pointCellCount` separately, sync both via `syncPointList(plusEqOp)`, then divide. This is the canonical OpenFOAM pattern.

34. **Layer normal sync bug.** After `syncTools::syncPointList(plusEqOp)` for `layerNormal_`, ALL `LAYER_CELL` points must be renormalized — not just newly classified ones. Points already classified locally get their normals doubled by the additive sync.

35. **FD gradient tests are serial-only in parallel.** Perturbation of a shared point only occurs on one rank, making the FD approximation incorrect. Parallel tests verify consistency/convergence instead.

36. **`reconstructPar` fails on optimizer output.** The optimizer writes mesh data without `pointProcAddressing`. Use `mpirun checkMesh -parallel` to verify parallel results instead of reconstructing.

37. **`minEqOp<vector>` for direction mask sync.** Component-wise min ensures zero propagates from any rank (if one rank sees an empty patch, the zero mask propagates to all ranks sharing those points).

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
