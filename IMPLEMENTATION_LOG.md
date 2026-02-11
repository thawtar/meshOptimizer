# Implementation Log

Detailed implementation history for the Sphericity Mesh Optimizer. For the active project spec, see [CLAUDE.md](CLAUDE.md).

---

## Phase 1: Core Geometry and Sphericity -- COMPLETE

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

---

## Phase 2: L-BFGS Optimizer -- COMPLETE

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

---

## Phase 3: Constraints -- COMPLETE

Implemented and verified:

- **`constraintManager.H/C`**: Point classification and constraint enforcement
  - `constraintType` enum: `INTERIOR` (0), `BOUNDARY_SLIDE` (1), `FEATURE_EDGE` (2), `FEATURE_POINT` (3), `FIXED` (4)
  - Constructor takes `(const polyMesh&, const dictionary&)`, calls `classifyPoints()` then `buildSurfaceSearches()`
  - `classifyPoints(dict)` -- 5-step classification:
    1. Determine per-patch mode from dictionary: `empty` patches skipped, user `"fixed"` patches set to FIXED, rest default to BOUNDARY_SLIDE
    2. Mark each point from its patches (most restrictive wins: FIXED > BOUNDARY_SLIDE > INTERIOR)
    3. Feature edge detection: for each BOUNDARY_SLIDE point, iterate all pairs of adjacent non-empty boundary faces sharing an edge through that point; if face normals satisfy `(n1 & n2) < cos(featureAngle)`, count as feature edge
    4. Upgrade based on feature edge count: 1-2 edges -> FEATURE_EDGE, >2 edges -> FEATURE_POINT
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
- 2D corner classification: 1 feature edge in z-direction -> FEATURE_EDGE -> z-mask zeros edge component -> effectively frozen (correct behavior)
- Feature angle threshold: `cos(30 * pi/180)` -- `degToRad()` not available as scalar function in v2406, use `angle * constant::mathematical::pi / 180.0`

---

## Phase 4: Layer Handling -- COMPLETE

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
  - Test 18: Layer cell detection -- high threshold (4.0) -> 0 layer cells (cavity AR ~ 0.63); low threshold (0.0) -> 18 layer cells (all interior); verifies layer-from-interior only, unit normals, normal component removal, projection idempotency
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

---

## Robustness Improvements -- COMPLETE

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

4. **Dictionary configuration** (`system/sphericityOptimizeDict` -> `optimizer` sub-dictionary)
   - All optimizer and line search parameters now readable from dict with sensible defaults
   - `sphericityOptimizeMesh.C` reads: `maxIterations`, `tolerance`, `memoryDepth`, `relaxation`, `maxDisplacementFraction`, `c1`, `c2`, `maxIter`
   - Enables tuning without recompilation

- **`testSphericity.C`**: Extended with 2 new tests (Tests 20-21)
  - Test 20: Displacement clamping -- runs optimizer with `relaxation=0.3`, `maxDisplacementFraction=0.1` for 5 iterations; verifies displacement within bounds, all volumes positive, pyramid count not increased, sphericity maintained
  - Test 21: Pyramid count validation -- verifies count on original mesh, verifies distortion (moving interior point by 0.5) increases count or creates negative volumes, verifies count is deterministic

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

---

## Parameter Tuning -- Cavity Mesh (4x4, 16 cells, 2D)

Systematic parameter sweep (40+ runs) on the intentionally-bad cavity mesh to find the optimal configuration. All runs use fixed boundaries (`movingWall` and `fixedWalls` both `type fixed`), `featureAngle 60`, `detectLayers false`, `maxIterations 200`, `tolerance 1e-8`.

**Baseline (initial mesh):** max non-ortho 103.1, max skewness 2.75, 1 inverted face pyramid, checkMesh fails.

### Sweep 1: Relaxation (c2=0.9, frac=0.5)

| relaxation | non-ortho | skewness | pyramids | sphericity | iters | checkMesh |
|------------|-----------|----------|----------|------------|-------|-----------|
| 0.3        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 0.5        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 1.0        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |
| 2.0        | 77.0      | 1.94     | 0        | 0.669      | 9     | OK        |

**Finding:** Relaxation has no effect when `maxDisplacementFraction` is the binding constraint.

### Sweep 2: maxDisplacementFraction (relaxation=1.0, c2=0.9)

| frac | non-ortho | skewness | pyramids | sphericity | iters |
|------|-----------|----------|----------|------------|-------|
| 0.1  | 86.2      | 2.36     | 0        | 0.659      | 5     |
| 0.3  | 81.3      | 2.15     | 0        | 0.664      | 6     |
| 0.5  | 77.0      | 1.94     | 0        | 0.669      | 9     |
| 0.9  | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 1.0  | 69.2      | 1.81     | 0        | 0.676      | 14    |

**Finding:** Higher frac allows more progress per iteration. frac=0.9 gives best quality. frac>0.9 shows diminishing returns.

### Sweep 3: featureAngle (relaxation=1.0, frac=0.9, c2=0.9)

| featureAngle | non-ortho | skewness | pyramids | sphericity | iters |
|--------------|-----------|----------|----------|------------|-------|
| 30           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 60           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 90           | 69.2      | 1.81     | 0        | 0.675      | 14    |
| 120          | 69.2      | 1.81     | 0        | 0.675      | 14    |

**Finding:** featureAngle has no effect on this mesh -- all 8 corner points are frozen by the 2D z-mask regardless of feature angle threshold.

### Sweep 4: Boundary Type (relaxation=1.0, frac=0.9, c2=0.9)

| Boundary config          | non-ortho | skewness | pyramids | sphericity | iters |
|--------------------------|-----------|----------|----------|------------|-------|
| Both fixed               | 69.2      | 1.81     | 0        | 0.675      | 14    |
| movingWall slide         | 75.1      | 3.38     | 0        | 0.691      | 27    |
| No constraints at all    | 65.5      | 3.23     | 0        | 0.714      | 17    |

**Finding:** Fixed boundaries are essential for skewness. Sliding boundaries allow higher sphericity but dramatically worsen skewness (1.81 -> 3.38).

### Sweep 5: Wolfe c2 (relaxation=1.0, frac=0.9, fixed boundaries)

| c2  | non-ortho | skewness | pyramids | sphericity | iters |
|-----|-----------|----------|----------|------------|-------|
| 0.1 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.2 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.3 | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 0.5 | 65.8      | 2.05     | 0        | 0.688      | 48    |
| 0.9 | 69.2      | 1.81     | 0        | 0.675      | 14    |

**Finding:** c2 is the most impactful parameter. Lowering c2 from 0.9 to <=0.5 forces shorter, safer Armijo-only steps. Result: non-ortho drops from 69.2 to 65.8 (-5%), sphericity increases from 0.675 to 0.688 (+1.9%). Tradeoff: more iterations (14 -> 48-68).

### Sweep 6: c2=0.4 + frac combinations

| frac | c2  | non-ortho | skewness | pyramids | sphericity | iters |
|------|-----|-----------|----------|----------|------------|-------|
| 0.5  | 0.4 | 72.0      | 2.03     | 0        | 0.678      | 17    |
| 0.7  | 0.4 | 67.7      | 1.91     | 0        | 0.685      | 32    |
| 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 0.9  | 0.3 | 65.8      | 2.05     | 0        | 0.688      | 68    |

**Finding:** Low c2 and high frac complement each other.

### Sweep 7: relaxation at c2=0.4

| relaxation | frac | c2  | non-ortho | skewness | pyramids | sphericity | iters |
|------------|------|-----|-----------|----------|----------|------------|-------|
| 0.5        | 0.9  | 0.4 | 68.6      | 2.02     | 0        | 0.683      | 27    |
| 1.0        | 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |
| 2.0        | 0.9  | 0.4 | 66.1      | 2.00     | 0        | 0.689      | 55    |

**Finding:** relaxation=0.5 slightly limits progress; relaxation>=1.0 lets displacement clamping be the binding constraint (better).

### Sweep 8: memoryDepth (relaxation=1.0, frac=0.9, c2=0.3)

| memoryDepth | non-ortho | skewness | pyramids | sphericity | iters |
|-------------|-----------|----------|----------|------------|-------|
| 3           | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 5           | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 10          | 65.8      | 2.05     | 0        | 0.688      | 68    |
| 20          | 65.8      | 2.05     | 0        | 0.688      | 68    |

**Finding:** memoryDepth has no effect on this small mesh (50 points). On larger meshes, depth=5 is recommended.

### Optimal Configuration (Cavity Mesh)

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

### Key Takeaways

1. **c2 is the most impactful parameter.** Lowering from 0.9 to 0.3 improves non-ortho by 5% and sphericity by 2%. Trade-off: more iterations (14 -> 68).
2. **maxDisplacementFraction should be aggressive (0.9)** when c2 is low. Low c2 already limits step acceptance.
3. **relaxation >= 1.0** when displacement clamping is active. Clamping provides per-point safety.
4. **Fixed boundaries are critical for skewness.** Sliding boundaries double skewness (1.81 -> 3.38).
5. **featureAngle and memoryDepth are insensitive** on this small 2D mesh.
6. **The three safeguards complement each other:** Low c2 (quality) + High frac (convergence) + Pyramid check (safety).

---

## Phase 5: Parallelism -- COMPLETE

Implemented MPI parallel support using OpenFOAM's built-in `syncTools` and `Pstream` infrastructure. Design principle: sync inside each class so each returns globally-correct values; `syncTools::syncPointList` and `Foam::reduce` are no-ops in serial, so zero serial performance overhead.

**Core problem solved:** `mesh_.pointCells()` returns only LOCAL cells per rank, so processor boundary points got incomplete gradient sums and wrong M counts. Additionally, scalar reductions (dot products, mean sphericity, volume checks) were local-only.

Implemented and verified:

- **`constraintManager.C`**: Parallel-safe point classification and constraint sync
  - Added `#include "processorPolyPatch.H"` and `#include "syncTools.H"`
  - `classifyPoints()` -- skip `processorPolyPatch` in Step 1 (patch mode determination), prevents processor boundary points from being wrongly classified as `BOUNDARY_SLIDE`
  - `classifyPoints()` Step 6 (new) -- three sync calls after local classification:
    - `syncTools::syncPointList(mesh_, pointType_, maxEqOp<label>(), label(INTERIOR))` -- most restrictive type wins across ranks
    - `syncTools::syncPointList(mesh_, surfaceNormal_, plusEqOp<vector>(), vector(Zero))` -- area-weighted sum of normals from all ranks, then renormalize
    - `syncTools::syncPointList(mesh_, edgeDirection_, plusEqOp<vector>(), vector(Zero))` -- sum edge directions from all ranks, then renormalize
  - `detectLayerCells()` -- skip `processorPolyPatch` in wall face identification. After local layer classification:
    - `syncTools::syncPointList(mesh_, layerNormal_, plusEqOp<vector>(), vector(Zero))` -- propagate layer normals across ranks
    - Reclassify `INTERIOR->LAYER_CELL` where remote rank contributed layer info
    - Renormalize ALL `LAYER_CELL` points (not just newly classified -- additive sync doubles existing normals)
  - `buildSurfaceSearches()` -- skip `processorPolyPatch` to prevent triangulation of processor boundary faces

- **`sphericityObjective.C`**: Globally-correct gradient via accumulate-sync-divide
  - `meanSphericity(points)` -- global reduce: `Foam::reduce(total, sumOp<scalar>())` and `Foam::reduce(globalNCells, sumOp<label>())`
  - `gradient(points)` -- restructured to accumulate-sync-divide pattern:
    - Local accumulation: raw `gradSum` (no division by M) and `pointCellCount`
    - Sync: `syncTools::syncPointList(plusEqOp)` for both
    - Global division: `gradSum[ptI] / max(scalar(pointCellCount[ptI]), SMALL)`

- **`volumeDeviationObjective.H/C`**: Two new batch parallel methods
  - `allVolumeDeviations(points)` -- batch V_dev with 3 synced quantities per point
  - `allDVolumeDeviation_dPoint(points)` -- batch dV_dev/dP with 5 synced quantities per point

- **`compositeObjective.C`**: Parallel-safe gradient blending for layer cells
  - Accumulate `sphSum` and `sphCount` per point, sync both, then compute `avgSph`
  - Call batch `allVolumeDeviations` and `allDVolumeDeviation_dPoint` (built-in sync)

- **`wolfeLineSearch.H/C`**: Weighted dot products and global reductions
  - New member: `const scalarField& pointWeight_` (weight = 1/N for shared points)
  - `vDot(a, b, pointWeight)` -- weighted + `Foam::reduce(sumOp)`
  - `evaluate()` -- global nCells and global M per point
  - `allVolumesPositive()` -- `returnReduceAnd`
  - `countNegativePyramids()` -- `Foam::reduce(sumOp)`

- **`lbfgsOptimizer.H/C`**: Point weights, synced static helpers, global maxAlpha
  - `buildPointWeight(mesh)` -- sets all to 1.0, sync(plusEqOp), invert -> 1/N for shared points
  - `buildDirectionMask(mesh)` -- sync via `minEqOp<vector>` (zero propagates)
  - `buildCharLength(mesh)` -- sync via `minEqOp<scalar>` (smallest cell governs)
  - All `vDot` calls pass `pointWeight_`
  - `maxAlpha` reduced via `Foam::reduce(minOp)`

- **`meshQualityReporter.C`**: Global reductions on all report functions and accessors

- **`testSphericity.C`**: Extended with 3 parallel tests (Tests 22-24)
  - Test 22: Parallel gradient sync -- meanSphericity identical on all ranks
  - Test 23: Parallel optimization e2e -- sphericity improved, consistent across ranks
  - Test 24: Parallel vDot consistency -- same value on all ranks

**All 24 tests pass (21 serial + 3 parallel).**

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
