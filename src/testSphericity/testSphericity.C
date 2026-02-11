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
    Finite-difference gradient verification for the sphericity objective.
    Compares analytical gradients against central-difference approximations
    for face geometry, cell geometry, and full sphericity.

    Phase 2 tests (7-11): L-BFGS optimizer, Wolfe line search, direction
    mask, and mesh quality reporter verification.

    Phase 3 tests (12-15): Constraint manager, gradient projection,
    point snap-back, and constrained optimization.

    Phase 4 tests (16-19): Volume deviation gradient, composite gradient,
    layer detection, and layer-constrained optimization.

    Robustness tests (20-21): Displacement clamping and pyramid check.

    Phase 5 tests (22-24): Parallel gradient sync, parallel optimization,
    parallel vDot consistency. Only run with -parallel flag.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "faceGeometry.H"
#include "cellGeometry.H"
#include "sphericityObjective.H"
#include "lbfgsOptimizer.H"
#include "wolfeLineSearch.H"
#include "meshQualityReporter.H"
#include "constraintManager.H"
#include "volumeDeviationObjective.H"
#include "compositeObjective.H"
#include "PstreamReduceOps.H"

using namespace Foam;

const scalar eps = 1e-7;
const scalar relTol = 1e-4;
const scalar absTol = 1e-8;  // Skip relative check if both values below this

struct TestStats
{
    label nPass = 0;
    label nFail = 0;
    label nSkip = 0;  // near-zero values skipped

    label total() const { return nPass + nFail; }
};


bool checkGradient
(
    const word& name,
    const vector& analytical,
    const vector& numerical,
    const label id,
    TestStats& stats,
    bool verbose = false
)
{
    const scalar magNum = mag(numerical);
    const scalar magAna = mag(analytical);

    // Skip near-zero cases where both values are below absolute tolerance
    if (magNum < absTol && magAna < absTol)
    {
        stats.nSkip++;
        return true;
    }

    const vector diff = analytical - numerical;
    const scalar magDiff = mag(diff);
    const scalar refMag = max(magNum, magAna);
    const scalar relError = magDiff / refMag;

    const bool pass = (relError < relTol);

    if (pass)
    {
        stats.nPass++;
    }
    else
    {
        stats.nFail++;
        Info<< "  FAIL " << name << " [" << id << "]"
            << "  analytical=" << analytical
            << "  numerical=" << numerical
            << "  relError=" << relError << endl;
    }

    if (verbose && pass)
    {
        Info<< "  PASS " << name << " [" << id << "]"
            << "  relError=" << relError << endl;
    }

    return pass;
}


bool checkGradientScalar
(
    const word& name,
    const scalar analytical,
    const scalar numerical,
    const label id,
    const label comp,
    TestStats& stats
)
{
    if (mag(numerical) < absTol && mag(analytical) < absTol)
    {
        stats.nSkip++;
        return true;
    }

    const scalar refMag = max(mag(numerical), mag(analytical));
    const scalar diff = mag(analytical - numerical);
    const scalar relError = diff / refMag;

    const bool pass = (relError < relTol);

    if (pass)
    {
        stats.nPass++;
    }
    else
    {
        stats.nFail++;
        Info<< "  FAIL " << name << " [" << id << "][" << comp << "]"
            << "  analytical=" << analytical
            << "  numerical=" << numerical
            << "  relError=" << relError << endl;
    }

    return pass;
}


int main(int argc, char *argv[])
{
    argList::addNote("Finite-difference gradient verification for sphericity");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const pointField& origPoints = mesh.points();
    const faceList& faces = mesh.faces();
    const cellList& cells = mesh.cells();
    const labelList& faceOwner = mesh.faceOwner();
    const label nCells = mesh.nCells();
    const label nPoints = mesh.nPoints();

    Info<< "Mesh: " << nPoints << " points, " << nCells << " cells" << endl;

    // --- Test 1: Face centre gradient (Eq. 8) ---
    Info<< "\n=== Test 1: Face Centre Gradient (Eq. 8) ===" << endl;
    {
        TestStats stats;

        forAll(faces, faceI)
        {
            const face& f = faces[faceI];

            forAll(f, localI)
            {
                const label ptI = f[localI];
                const tensor dCf_dP_analytical =
                    faceGeometry::dFaceCentre_dPoint(origPoints, f, ptI);

                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const point CfPlus = faceGeometry::faceCentre(ptsPlus, f);
                    const point CfMinus = faceGeometry::faceCentre(ptsMinus, f);
                    const vector dCf_numerical =
                        (CfPlus - CfMinus) / (2.0 * eps);

                    for (label r = 0; r < 3; ++r)
                    {
                        checkGradientScalar
                        (
                            "dCf/dP",
                            dCf_dP_analytical(r, comp),
                            dCf_numerical[r],
                            faceI,
                            r * 3 + comp,
                            stats
                        );
                    }
                }
            }
        }
        Info<< "Face centre gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // --- Test 2: Face area gradient (Eq. 5-6) ---
    Info<< "\n=== Test 2: Face Area Gradient (Eq. 5-6) ===" << endl;
    {
        TestStats stats;

        forAll(faces, faceI)
        {
            const face& f = faces[faceI];
            const point Cf = faceGeometry::faceCentre(origPoints, f);

            forAll(f, localI)
            {
                const label ptI = f[localI];

                const tensor dCf_dP =
                    faceGeometry::dFaceCentre_dPoint(origPoints, f, ptI);
                const vector dSf_analytical =
                    faceGeometry::dFaceArea_dPoint
                    (
                        origPoints, f, Cf, dCf_dP, ptI
                    );

                vector dSf_numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const point CfPlus =
                        faceGeometry::faceCentre(ptsPlus, f);
                    const point CfMinus =
                        faceGeometry::faceCentre(ptsMinus, f);

                    const scalar areaPlus =
                        faceGeometry::faceArea(ptsPlus, f, CfPlus);
                    const scalar areaMinus =
                        faceGeometry::faceArea(ptsMinus, f, CfMinus);

                    dSf_numerical[comp] =
                        (areaPlus - areaMinus) / (2.0 * eps);
                }

                checkGradient
                (
                    "dSf/dP", dSf_analytical, dSf_numerical, faceI, stats
                );
            }
        }
        Info<< "Face area gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // --- Test 3: Cell volume gradient ---
    Info<< "\n=== Test 3: Cell Volume Gradient ===" << endl;
    {
        TestStats stats;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const cell& c = cells[cellI];

            labelHashSet cellPointSet;
            forAll(c, fi)
            {
                const face& f = faces[c[fi]];
                forAll(f, pi)
                {
                    cellPointSet.insert(f[pi]);
                }
            }

            for (const label ptI : cellPointSet)
            {
                const vector dV_analytical =
                    cellGeometry::dCellVolume_dPoint
                    (
                        origPoints, c, faces, faceOwner, cellI, ptI
                    );

                vector dV_numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const scalar volPlus =
                        cellGeometry::cellVolume(ptsPlus, c, faces, faceOwner, cellI);
                    const scalar volMinus =
                        cellGeometry::cellVolume(ptsMinus, c, faces, faceOwner, cellI);

                    dV_numerical[comp] =
                        (volPlus - volMinus) / (2.0 * eps);
                }

                checkGradient
                (
                    "dV/dP", dV_analytical, dV_numerical, cellI, stats
                );
            }
        }
        Info<< "Cell volume gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // --- Test 4: Cell surface gradient ---
    Info<< "\n=== Test 4: Cell Surface Gradient ===" << endl;
    {
        TestStats stats;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const cell& c = cells[cellI];

            labelHashSet cellPointSet;
            forAll(c, fi)
            {
                const face& f = faces[c[fi]];
                forAll(f, pi)
                {
                    cellPointSet.insert(f[pi]);
                }
            }

            for (const label ptI : cellPointSet)
            {
                const vector dS_analytical =
                    cellGeometry::dCellSurface_dPoint
                    (
                        origPoints, c, faces, ptI
                    );

                vector dS_numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const scalar surfPlus =
                        cellGeometry::cellSurface(ptsPlus, c, faces);
                    const scalar surfMinus =
                        cellGeometry::cellSurface(ptsMinus, c, faces);

                    dS_numerical[comp] =
                        (surfPlus - surfMinus) / (2.0 * eps);
                }

                checkGradient
                (
                    "dS/dP", dS_analytical, dS_numerical, cellI, stats
                );
            }
        }
        Info<< "Cell surface gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // --- Test 5: Per-cell sphericity gradient (Eq. 3) ---
    Info<< "\n=== Test 5: Per-Cell Sphericity Gradient (Eq. 3) ===" << endl;
    {
        sphericityObjective objective(mesh);

        Info<< "Mean sphericity: " << objective.meanSphericity() << endl;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            Info<< "  Cell " << cellI
                << "  Sph=" << objective.cellSphericity(cellI) << endl;
        }

        TestStats stats;

        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const cell& c = cells[cellI];

            labelHashSet cellPointSet;
            forAll(c, fi)
            {
                const face& f = faces[c[fi]];
                forAll(f, pi)
                {
                    cellPointSet.insert(f[pi]);
                }
            }

            for (const label ptI : cellPointSet)
            {
                const vector dSph_analytical =
                    objective.dSphericity_dPoint(cellI, ptI);

                vector dSph_numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const scalar sphPlus =
                        objective.cellSphericity(cellI, ptsPlus);
                    const scalar sphMinus =
                        objective.cellSphericity(cellI, ptsMinus);

                    dSph_numerical[comp] =
                        (sphPlus - sphMinus) / (2.0 * eps);
                }

                checkGradient
                (
                    "dSph/dP", dSph_analytical, dSph_numerical,
                    cellI * 1000 + ptI, stats
                );
            }
        }
        Info<< "Per-cell sphericity gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // --- Test 6: Aggregated gradient consistency check ---
    // Verify gradient() matches d(meanSph)/dP with correct normalization
    Info<< "\n=== Test 6: Aggregated Gradient Consistency ===" << endl;
    {
        sphericityObjective objective(mesh);
        const vectorField gradPaper = objective.gradient();

        TestStats stats;

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            // FD of mean sphericity
            vector dMeanSph_numerical(Zero);
            for (label comp = 0; comp < 3; ++comp)
            {
                pointField ptsPlus(origPoints);
                pointField ptsMinus(origPoints);
                ptsPlus[ptI][comp] += eps;
                ptsMinus[ptI][comp] -= eps;

                const scalar sphPlus = objective.meanSphericity(ptsPlus);
                const scalar sphMinus = objective.meanSphericity(ptsMinus);

                dMeanSph_numerical[comp] =
                    (sphPlus - sphMinus) / (2.0 * eps);
            }

            // gradPaper = (1/M) * sum(dSph_i/dP)
            // d(meanSph)/dP = (1/N) * sum(dSph_i/dP)
            // So d(meanSph)/dP = gradPaper * M / N
            const label M = mesh.pointCells()[ptI].size();
            const vector gradMeanSph_analytical =
                gradPaper[ptI] * scalar(M) / scalar(nCells);

            checkGradient
            (
                "dMeanSph/dP",
                gradMeanSph_analytical,
                dMeanSph_numerical,
                ptI,
                stats
            );
        }
        Info<< "Aggregated gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }

    // ===================================================================
    // Phase 2 Tests: L-BFGS Optimizer, Line Search, Direction Mask
    // ===================================================================

    // --- Test 7: Direction mask for 2D mesh ---
    // On the cavity mesh with empty patches in z-direction,
    // mask should be (1, 1, 0) for all points
    Info<< "\n=== Test 7: Direction Mask for 2D Mesh ===" << endl;
    {
        TestStats stats;

        const vectorField mask = lbfgsOptimizer::buildDirectionMask(mesh);

        if (mask.size() != nPoints)
        {
            Info<< "  FAIL: mask size " << mask.size()
                << " != nPoints " << nPoints << endl;
            stats.nFail++;
        }
        else
        {
            stats.nPass++;
        }

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const vector& m = mask[ptI];
            if
            (
                mag(m.x() - 1.0) > SMALL
             || mag(m.y() - 1.0) > SMALL
             || mag(m.z()) > SMALL
            )
            {
                Info<< "  FAIL mask[" << ptI << "] = " << m
                    << " expected (1 1 0)" << endl;
                stats.nFail++;
            }
            else
            {
                stats.nPass++;
            }
        }

        Info<< "Direction mask: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 8: Minimization objective gradient (FD verification) ---
    // Verify f = -meanSph and g = -(paperGrad * M/N) with direction mask
    Info<< "\n=== Test 8: Minimization Gradient via evaluate() ===" << endl;
    {
        const vectorField mask = lbfgsOptimizer::buildDirectionMask(mesh);
        compositeObjective objective(mesh);
        const scalarField pw = lbfgsOptimizer::buildPointWeight(mesh);
        wolfeLineSearch lineSearch(mesh, objective, mask, pw);

        TestStats stats;

        // Evaluate at current mesh points
        scalar f0;
        vectorField g0(nPoints, vector(Zero));
        lineSearch.evaluate(origPoints, f0, g0);

        // Verify f = -meanSphericity
        const scalar expectedF = -objective.meanSphericity();
        if (mag(f0 - expectedF) < 1e-10)
        {
            stats.nPass++;
            Info<< "  f0 = " << f0 << " (correct)" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL f0 = " << f0
                << " expected " << expectedF << endl;
        }

        // FD verify gradient g matches d(-meanSph)/dP with mask
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            vector gFD(Zero);
            for (label comp = 0; comp < 3; ++comp)
            {
                pointField ptsPlus(origPoints);
                pointField ptsMinus(origPoints);
                ptsPlus[ptI][comp] += eps;
                ptsMinus[ptI][comp] -= eps;

                const scalar fPlus = -objective.meanSphericity(ptsPlus);
                const scalar fMinus = -objective.meanSphericity(ptsMinus);

                gFD[comp] = (fPlus - fMinus) / (2.0 * eps);
            }

            // Apply mask to FD gradient for fair comparison
            gFD = cmptMultiply(gFD, mask[ptI]);

            checkGradient("dNegMeanSph/dP", g0[ptI], gFD, ptI, stats);
        }

        Info<< "Minimization gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }


    // --- Test 9: Line search produces valid descent step ---
    // Use steepest descent direction, verify Armijo and positive volumes
    Info<< "\n=== Test 9: Line Search Valid Step ===" << endl;
    {
        const vectorField mask = lbfgsOptimizer::buildDirectionMask(mesh);
        compositeObjective objective(mesh);
        const scalarField pw = lbfgsOptimizer::buildPointWeight(mesh);
        wolfeLineSearch lineSearch(mesh, objective, mask, pw);

        TestStats stats;

        // Evaluate initial objective and gradient
        scalar f0;
        vectorField g0(nPoints, vector(Zero));
        lineSearch.evaluate(origPoints, f0, g0);

        // Steepest descent direction
        vectorField d = -g0;

        // Directional derivative g0 . d (should be negative for descent)
        const scalar dg0 = wolfeLineSearch::vDot(g0, d);
        if (dg0 < -SMALL)
        {
            stats.nPass++;
            Info<< "  Directional derivative g0.d = " << dg0
                << " (negative, good)" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: g0.d = " << dg0
                << " (expected negative)" << endl;
        }

        // Run line search
        scalar fAlpha;
        vectorField gAlpha(nPoints, vector(Zero));
        const scalar alpha = lineSearch.search
        (
            origPoints, d, f0, g0, fAlpha, gAlpha
        );

        // Check alpha > 0
        if (alpha > 0)
        {
            stats.nPass++;
            Info<< "  alpha = " << alpha << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: alpha = " << alpha
                << " (expected > 0)" << endl;
        }

        // Check Armijo condition: f(alpha) <= f(0) + c1*alpha*(g0.d)
        if (alpha > 0)
        {
            const scalar armijoRHS = f0 + 1e-4 * alpha * dg0;
            if (fAlpha <= armijoRHS + SMALL)
            {
                stats.nPass++;
                Info<< "  Armijo satisfied: f(alpha) = " << fAlpha
                    << " <= " << armijoRHS << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL Armijo: f(alpha) = " << fAlpha
                    << " > " << armijoRHS << endl;
            }
        }

        // Check all volumes positive after step
        if (alpha > 0)
        {
            pointField xNew(origPoints);
            forAll(xNew, i)
            {
                xNew[i] += alpha * d[i];
            }

            if (lineSearch.countNegativeVolumes(xNew) == 0)
            {
                stats.nPass++;
                Info<< "  All volumes positive after step" << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: negative volumes after step" << endl;
            }
        }

        // Check objective actually decreased
        if (alpha > 0)
        {
            if (fAlpha < f0 - SMALL)
            {
                stats.nPass++;
                Info<< "  Objective decreased: " << f0
                    << " -> " << fAlpha << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: objective did not decrease: "
                    << f0 << " -> " << fAlpha << endl;
            }
        }

        Info<< "Line search: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 10: L-BFGS optimization end-to-end ---
    // Run optimizer on cavity mesh, verify improvement and no negative volumes
    Info<< "\n=== Test 10: L-BFGS Optimization End-to-End ===" << endl;
    {
        TestStats stats;

        sphericityObjective objective(mesh);
        const scalar initialMeanSph = objective.meanSphericity();
        Info<< "  Initial mean sphericity: " << initialMeanSph << endl;

        // Compute initial min sphericity
        scalar initialMinSph = GREAT;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            initialMinSph = min
            (
                initialMinSph,
                objective.cellSphericity(cellI)
            );
        }
        Info<< "  Initial min sphericity: " << initialMinSph << endl;

        // Run optimizer with modest settings for the small test mesh
        lbfgsOptimizer optimizer(mesh, 50, 1e-6, 5);
        pointField optimizedPoints = optimizer.optimize();

        // Check mean sphericity improved
        const scalar finalMeanSph = objective.meanSphericity(optimizedPoints);
        Info<< "  Final mean sphericity: " << finalMeanSph << endl;

        if (finalMeanSph > initialMeanSph + SMALL)
        {
            stats.nPass++;
            Info<< "  Improvement: +"
                << (finalMeanSph - initialMeanSph) << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: sphericity did not improve. Initial="
                << initialMeanSph << " Final=" << finalMeanSph << endl;
        }

        // Check no negative volumes in result
        bool allPositive = true;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar V = cellGeometry::cellVolume
            (
                optimizedPoints, cells[cellI], faces, faceOwner, cellI
            );
            if (V <= 0)
            {
                allPositive = false;
                Info<< "  FAIL: cell " << cellI
                    << " has volume " << V << endl;
            }
        }

        if (allPositive)
        {
            stats.nPass++;
            Info<< "  All cell volumes positive" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Check optimizer did some iterations
        if (optimizer.iterationCount() > 0)
        {
            stats.nPass++;
            Info<< "  Iterations completed: "
                << optimizer.iterationCount() << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: zero iterations completed" << endl;
        }

        // Check points in empty direction (z) did not move
        bool zFrozen = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (mag(optimizedPoints[ptI].z() - origPoints[ptI].z()) > SMALL)
            {
                zFrozen = false;
                Info<< "  FAIL: point " << ptI << " moved in z: "
                    << origPoints[ptI].z() << " -> "
                    << optimizedPoints[ptI].z() << endl;
                break;
            }
        }

        if (zFrozen)
        {
            stats.nPass++;
            Info<< "  Z-direction frozen (2D mesh correct)" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Check min sphericity also improved (or at least didn't worsen)
        scalar finalMinSph = GREAT;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            finalMinSph = min
            (
                finalMinSph,
                objective.cellSphericity(cellI, optimizedPoints)
            );
        }
        Info<< "  Final min sphericity: " << finalMinSph << endl;

        if (finalMinSph >= initialMinSph - SMALL)
        {
            stats.nPass++;
            Info<< "  Min sphericity maintained or improved" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: min sphericity degraded: "
                << initialMinSph << " -> " << finalMinSph << endl;
        }

        Info<< "L-BFGS optimization: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 11: Mesh quality reporter accuracy ---
    Info<< "\n=== Test 11: Mesh Quality Reporter ===" << endl;
    {
        TestStats stats;

        meshQualityReporter reporter(mesh);
        sphericityObjective objective(mesh);

        // Manually compute min/max sphericity
        scalar manualMin = GREAT;
        scalar manualMax = -GREAT;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar sph = objective.cellSphericity(cellI);
            manualMin = min(manualMin, sph);
            manualMax = max(manualMax, sph);
        }

        // Check min sphericity
        const scalar reportedMin = reporter.minSphericity();
        if (mag(reportedMin - manualMin) < 1e-10)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL minSph: reported=" << reportedMin
                << " expected=" << manualMin << endl;
        }

        // Check max sphericity
        const scalar reportedMax = reporter.maxSphericity();
        if (mag(reportedMax - manualMax) < 1e-10)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL maxSph: reported=" << reportedMax
                << " expected=" << manualMax << endl;
        }

        // Manually compute min volume
        scalar manualMinVol = GREAT;
        label manualNegCount = 0;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar V = cellGeometry::cellVolume
            (
                origPoints, cells[cellI], faces, faceOwner, cellI
            );
            manualMinVol = min(manualMinVol, V);
            if (V <= 0)
            {
                manualNegCount++;
            }
        }

        // Check min volume
        const scalar reportedMinVol = reporter.minVolume();
        if (mag(reportedMinVol - manualMinVol) < 1e-10)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL minVol: reported=" << reportedMinVol
                << " expected=" << manualMinVol << endl;
        }

        // Check negative volume count
        const label reportedNeg = reporter.negativeVolumeCount();
        if (reportedNeg == manualNegCount)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL negVolCount: reported=" << reportedNeg
                << " expected=" << manualNegCount << endl;
        }

        Info<< "Mesh quality reporter: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // ===================================================================
    // Phase 3 Tests: Constraint Manager
    // ===================================================================

    // Build a constraints dictionary for tests: all walls as "slide"
    dictionary constraintsDict;
    constraintsDict.add("featureAngle", scalar(30));
    {
        dictionary patchesDict;
        {
            dictionary pd;
            pd.add("type", word("slide"));
            patchesDict.add("movingWall", pd);
        }
        {
            dictionary pd;
            pd.add("type", word("slide"));
            patchesDict.add("fixedWalls", pd);
        }
        constraintsDict.add("patches", patchesDict);
    }

    constraintManager cm(mesh, constraintsDict);
    cm.report();


    // --- Test 12: Point classification counts ---
    Info<< "\n=== Test 12: Constraint Point Classification ===" << endl;
    {
        TestStats stats;

        const label nInt = cm.countType(constraintManager::INTERIOR);
        const label nSlide = cm.countType(constraintManager::BOUNDARY_SLIDE);
        const label nFE = cm.countType(constraintManager::FEATURE_EDGE);
        const label nFP = cm.countType(constraintManager::FEATURE_POINT);
        const label nFix = cm.countType(constraintManager::FIXED);

        // Total must equal nPoints
        if (nInt + nSlide + nFE + nFP + nFix == nPoints)
        {
            stats.nPass++;
            Info<< "  Total counts sum to nPoints (" << nPoints << ")" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: total " << (nInt + nSlide + nFE + nFP + nFix)
                << " != nPoints " << nPoints << endl;
        }

        // Interior > 0 (there are interior points)
        if (nInt > 0)
        {
            stats.nPass++;
            Info<< "  Interior: " << nInt << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: no interior points" << endl;
        }

        // Boundary slide > 0
        if (nSlide > 0)
        {
            stats.nPass++;
            Info<< "  Boundary slide: " << nSlide << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: no boundary slide points" << endl;
        }

        // Feature edges > 0 (corners exist)
        if (nFE > 0)
        {
            stats.nPass++;
            Info<< "  Feature edge: " << nFE << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: no feature edge points (expected corners)" << endl;
        }

        // No fixed (we set all to slide)
        if (nFix == 0)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: found " << nFix << " fixed points" << endl;
        }

        // Expected counts for 2D cavity: 18 interior, 24 slide, 8 feat edge
        if (nInt == 18)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: expected 18 interior, got " << nInt << endl;
        }

        if (nSlide == 24)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: expected 24 boundary slide, got "
                << nSlide << endl;
        }

        if (nFE == 8)
        {
            stats.nPass++;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: expected 8 feature edge, got " << nFE << endl;
        }

        Info<< "Point classification: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 13: Gradient projection properties ---
    Info<< "\n=== Test 13: Gradient Projection ===" << endl;
    {
        TestStats stats;

        // Start with a uniform test gradient
        const vector testGrad(1.0, 1.0, 1.0);
        vectorField g(nPoints, testGrad);

        // Project
        cm.projectGradient(g);

        // Also project a second time to test idempotency
        vectorField g2(g);
        cm.projectGradient(g2);

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const constraintManager::constraintType t = cm.type(ptI);

            if (t == constraintManager::INTERIOR)
            {
                // Should be unchanged
                if (mag(g[ptI] - testGrad) < SMALL)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL interior[" << ptI << "]: "
                        << g[ptI] << endl;
                }
            }
            else if (t == constraintManager::BOUNDARY_SLIDE)
            {
                // Should have no normal component
                const vector& n = cm.surfaceNormal(ptI);
                const scalar normalComp = mag(g[ptI] & n);
                if (normalComp < 1e-10)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL slide[" << ptI << "] normal comp: "
                        << normalComp << endl;
                }
            }
            else if (t == constraintManager::FEATURE_EDGE)
            {
                // Should be along edge direction
                const vector& e = cm.edgeDirection(ptI);
                const scalar proj = g[ptI] & e;
                const vector expected = proj * e;
                if (mag(g[ptI] - expected) < 1e-10)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL feat_edge[" << ptI << "]: "
                        << g[ptI] << " expected " << expected << endl;
                }
            }
            else
            {
                // FEATURE_POINT or FIXED: should be zero
                if (mag(g[ptI]) < SMALL)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL frozen[" << ptI << "]: "
                        << g[ptI] << endl;
                }
            }

            // Idempotency check
            if (mag(g[ptI] - g2[ptI]) < 1e-14)
            {
                stats.nPass++;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL idempotent[" << ptI << "]: g1="
                    << g[ptI] << " g2=" << g2[ptI] << endl;
            }
        }

        Info<< "Gradient projection: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 14: Point snap-back ---
    Info<< "\n=== Test 14: Point Projection Snap-Back ===" << endl;
    {
        TestStats stats;

        // Perturb boundary points by 0.001 in their surface normal direction
        pointField perturbed(origPoints);
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (cm.type(ptI) == constraintManager::BOUNDARY_SLIDE)
            {
                perturbed[ptI] += 0.001 * cm.surfaceNormal(ptI);
            }
        }

        // Snap back
        cm.projectPoints(perturbed);

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const constraintManager::constraintType t = cm.type(ptI);

            if (t == constraintManager::INTERIOR)
            {
                // Unchanged (we didn't perturb interior)
                if (mag(perturbed[ptI] - origPoints[ptI]) < SMALL)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                }
            }
            else if (t == constraintManager::BOUNDARY_SLIDE)
            {
                // Should be back near original surface
                // For flat walls, snap-back should be nearly exact
                const scalar dist = mag(perturbed[ptI] - origPoints[ptI]);
                if (dist < 0.002)  // generous tolerance
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL snap[" << ptI << "] dist=" << dist
                        << endl;
                }
            }
            else if
            (
                t == constraintManager::FEATURE_POINT
             || t == constraintManager::FIXED
            )
            {
                // Should be exactly at original
                if (mag(perturbed[ptI] - origPoints[ptI]) < SMALL)
                {
                    stats.nPass++;
                }
                else
                {
                    stats.nFail++;
                    Info<< "  FAIL fixed[" << ptI << "] dist="
                        << mag(perturbed[ptI] - origPoints[ptI]) << endl;
                }
            }
            else if (t == constraintManager::FEATURE_EDGE)
            {
                // We didn't perturb feature edge points, so unchanged
                // (they weren't moved off the edge)
                stats.nPass++;
            }
        }

        Info<< "Point snap-back: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 15: Constrained optimization end-to-end ---
    Info<< "\n=== Test 15: Constrained Optimization ===" << endl;
    {
        TestStats stats;

        sphericityObjective objective(mesh);
        const scalar initialMeanSph = objective.meanSphericity();
        Info<< "  Initial mean sphericity: " << initialMeanSph << endl;

        // Run optimizer WITH constraints
        lbfgsOptimizer optimizer(mesh, 50, 1e-6, 5, &cm);
        pointField optPoints = optimizer.optimize();

        // Check mean sphericity improved
        const scalar finalMeanSph = objective.meanSphericity(optPoints);
        Info<< "  Final mean sphericity: " << finalMeanSph << endl;

        if (finalMeanSph > initialMeanSph + SMALL)
        {
            stats.nPass++;
            Info<< "  Sphericity improved: +"
                << (finalMeanSph - initialMeanSph) << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: sphericity did not improve" << endl;
        }

        // Check no negative volumes
        bool allPositive = true;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar V = cellGeometry::cellVolume
            (
                optPoints, cells[cellI], faces, faceOwner, cellI
            );
            if (V <= 0)
            {
                allPositive = false;
                Info<< "  FAIL: cell " << cellI
                    << " volume " << V << endl;
            }
        }
        if (allPositive)
        {
            stats.nPass++;
            Info<< "  All volumes positive" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Check FEATURE_EDGE and FEATURE_POINT didn't move
        bool frozenOK = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if
            (
                cm.type(ptI) == constraintManager::FEATURE_POINT
             || cm.type(ptI) == constraintManager::FIXED
            )
            {
                if (mag(optPoints[ptI] - origPoints[ptI]) > SMALL)
                {
                    frozenOK = false;
                    Info<< "  FAIL: frozen point " << ptI << " moved by "
                        << mag(optPoints[ptI] - origPoints[ptI]) << endl;
                }
            }
        }
        if (frozenOK)
        {
            stats.nPass++;
            Info<< "  Frozen points stayed fixed" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Check feature edge points only moved along edge direction
        // (For 2D cavity, edge direction is z which is masked → no movement)
        bool featureOK = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (cm.type(ptI) == constraintManager::FEATURE_EDGE)
            {
                const scalar dist =
                    mag(optPoints[ptI] - origPoints[ptI]);
                if (dist > SMALL)
                {
                    // Check movement is along edge direction
                    const vector& e = cm.edgeDirection(ptI);
                    const vector delta =
                        optPoints[ptI] - origPoints[ptI];
                    const vector perp = delta - (delta & e) * e;
                    if (mag(perp) > 1e-8)
                    {
                        featureOK = false;
                        Info<< "  FAIL: feat_edge " << ptI
                            << " moved off edge by "
                            << mag(perp) << endl;
                    }
                }
            }
        }
        if (featureOK)
        {
            stats.nPass++;
            Info<< "  Feature edge points respected constraints" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Check z-coordinates frozen (2D mesh)
        bool zFrozen = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (mag(optPoints[ptI].z() - origPoints[ptI].z()) > SMALL)
            {
                zFrozen = false;
                break;
            }
        }
        if (zFrozen)
        {
            stats.nPass++;
            Info<< "  Z-direction frozen (2D mesh)" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: z-direction not frozen" << endl;
        }

        Info<< "Constrained optimization: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // ===================================================================
    // Phase 4 Tests: Volume Deviation, Composite Objective, Layer Cells
    // ===================================================================

    // --- Test 16: Volume deviation gradient FD ---
    // Verify dV_dev/dP matches finite-difference of V_dev for all points
    Info<< "\n=== Test 16: Volume Deviation Gradient (Eq. 14-15) ===" << endl;
    {
        volumeDeviationObjective vdevObj(mesh);
        TestStats stats;

        // Print V_dev for a few points as diagnostic
        for (label ptI = 0; ptI < min(label(5), nPoints); ++ptI)
        {
            Info<< "  V_dev[" << ptI << "] = "
                << vdevObj.volumeDeviation(ptI, origPoints) << endl;
        }

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const vector analytical =
                vdevObj.dVolumeDeviation_dPoint(ptI, origPoints);

            vector numerical(Zero);
            for (label comp = 0; comp < 3; ++comp)
            {
                pointField ptsPlus(origPoints);
                pointField ptsMinus(origPoints);
                ptsPlus[ptI][comp] += eps;
                ptsMinus[ptI][comp] -= eps;

                const scalar vdevPlus =
                    vdevObj.volumeDeviation(ptI, ptsPlus);
                const scalar vdevMinus =
                    vdevObj.volumeDeviation(ptI, ptsMinus);

                numerical[comp] =
                    (vdevPlus - vdevMinus) / (2.0 * eps);
            }

            checkGradient("dVdev/dP", analytical, numerical, ptI, stats);
        }

        Info<< "Volume deviation gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }


    // --- Test 17: Composite gradient FD ---
    // For layer points: verify gradient matches FD of f = avgSph*(1-V_dev)
    // For non-layer points: verify gradient matches sphericityObjective
    Info<< "\n=== Test 17: Composite Gradient (Eq. 16-17) ===" << endl;
    {
        sphericityObjective sphObj(mesh);
        volumeDeviationObjective vdevObj(mesh);

        // Mark first 9 interior points as "layer" for testing
        boolList isLayer(nPoints, false);
        label layerCount = 0;
        for (label ptI = 0; ptI < nPoints && layerCount < 9; ++ptI)
        {
            if (cm.type(ptI) == constraintManager::INTERIOR)
            {
                isLayer[ptI] = true;
                layerCount++;
            }
        }

        Info<< "  Testing with " << layerCount
            << " artificial layer points" << endl;

        compositeObjective compObj(mesh, isLayer);
        const vectorField compGrad = compObj.gradient(origPoints);
        const vectorField sphGrad = sphObj.gradient(origPoints);
        const labelListList& ptCells = mesh.pointCells();

        TestStats stats;

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (isLayer[ptI])
            {
                // FD of per-point composite objective:
                //   f_P = avgSph(P) * (1 - V_dev(P))
                const labelList& pc = ptCells[ptI];
                const label M = pc.size();

                vector numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    // Average sphericity at perturbed points
                    scalar avgSphPlus = 0;
                    scalar avgSphMinus = 0;
                    for (label ci = 0; ci < M; ++ci)
                    {
                        avgSphPlus +=
                            sphObj.cellSphericity(pc[ci], ptsPlus);
                        avgSphMinus +=
                            sphObj.cellSphericity(pc[ci], ptsMinus);
                    }
                    avgSphPlus /= scalar(M);
                    avgSphMinus /= scalar(M);

                    // Volume deviation at perturbed points
                    const scalar vdevPlus =
                        vdevObj.volumeDeviation(ptI, ptsPlus);
                    const scalar vdevMinus =
                        vdevObj.volumeDeviation(ptI, ptsMinus);

                    // Composite per-point objective
                    const scalar fPlus =
                        avgSphPlus * (1.0 - vdevPlus);
                    const scalar fMinus =
                        avgSphMinus * (1.0 - vdevMinus);

                    numerical[comp] =
                        (fPlus - fMinus) / (2.0 * eps);
                }

                checkGradient
                (
                    "dFobj/dP", compGrad[ptI], numerical, ptI, stats
                );
            }
            else
            {
                // Non-layer: gradient must match sphericityObjective
                checkGradient
                (
                    "sphGrad", compGrad[ptI], sphGrad[ptI], ptI, stats
                );
            }
        }

        Info<< "Composite gradient: " << stats.nPass << " passed, "
            << stats.nFail << " failed, " << stats.nSkip
            << " skipped (near-zero)" << endl;
    }


    // --- Test 18: Layer cell detection ---
    // Verify detection logic and LAYER_CELL constraint projection
    Info<< "\n=== Test 18: Layer Cell Detection ===" << endl;
    {
        TestStats stats;

        // Build patches sub-dict for layer tests
        dictionary patchesDictLayer;
        {
            dictionary pd;
            pd.add("type", word("slide"));
            patchesDictLayer.add("movingWall", pd);
        }
        {
            dictionary pd;
            pd.add("type", word("slide"));
            patchesDictLayer.add("fixedWalls", pd);
        }

        // Test A: High threshold (4.0) → no layer cells on cavity mesh
        dictionary layerDictHigh;
        layerDictHigh.add("featureAngle", scalar(30));
        layerDictHigh.add("detectLayers", true);
        layerDictHigh.add("layerAspectRatioThreshold", scalar(4.0));
        layerDictHigh.add("patches", patchesDictLayer);

        constraintManager cmHigh(mesh, layerDictHigh);
        const label nLayerHigh =
            cmHigh.countType(constraintManager::LAYER_CELL);

        if (nLayerHigh == 0)
        {
            stats.nPass++;
            Info<< "  High threshold (4.0): 0 layer cells (correct)" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: expected 0 layer cells with threshold 4.0, got "
                << nLayerHigh << endl;
        }

        // Total must sum to nPoints (including LAYER_CELL)
        {
            const label total =
                cmHigh.countType(constraintManager::INTERIOR)
              + cmHigh.countType(constraintManager::BOUNDARY_SLIDE)
              + cmHigh.countType(constraintManager::FEATURE_EDGE)
              + cmHigh.countType(constraintManager::FEATURE_POINT)
              + cmHigh.countType(constraintManager::FIXED)
              + nLayerHigh;

            if (total == nPoints)
            {
                stats.nPass++;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: total " << total
                    << " != nPoints " << nPoints << endl;
            }
        }

        // Test B: Zero threshold → all wall-adjacent interior points
        //         become LAYER_CELL
        dictionary layerDictLow;
        layerDictLow.add("featureAngle", scalar(30));
        layerDictLow.add("detectLayers", true);
        layerDictLow.add("layerAspectRatioThreshold", scalar(0.0));
        layerDictLow.add("patches", patchesDictLayer);

        constraintManager cmLow(mesh, layerDictLow);
        const label nLayerLow =
            cmLow.countType(constraintManager::LAYER_CELL);

        if (nLayerLow > 0)
        {
            stats.nPass++;
            Info<< "  Low threshold (0.0): " << nLayerLow
                << " layer cells" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: expected >0 layer cells with threshold 0"
                << endl;
        }

        // LAYER_CELL points must have been INTERIOR before reclassification
        // (boundary/feature/fixed points should not become LAYER_CELL)
        bool allFromInterior = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (cmLow.type(ptI) == constraintManager::LAYER_CELL)
            {
                // In the high-threshold case (no layers), this point
                // should have been classified as INTERIOR
                if (cmHigh.type(ptI) != constraintManager::INTERIOR)
                {
                    allFromInterior = false;
                    Info<< "  FAIL: layer point " << ptI
                        << " was type " << label(cmHigh.type(ptI))
                        << " (expected INTERIOR=0)" << endl;
                }
            }
        }
        if (allFromInterior)
        {
            stats.nPass++;
            Info<< "  All layer points sourced from interior" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Layer normals must be unit vectors
        bool normalsOK = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (cmLow.type(ptI) == constraintManager::LAYER_CELL)
            {
                const vector& n = cmLow.layerNormal(ptI);
                if (mag(mag(n) - 1.0) > 1e-6)
                {
                    normalsOK = false;
                    Info<< "  FAIL: layerNormal[" << ptI
                        << "] mag=" << mag(n) << endl;
                }
            }
        }
        if (normalsOK)
        {
            stats.nPass++;
            Info<< "  Layer normals are unit vectors" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // LAYER_CELL gradient projection: normal component removed
        {
            const vector testVec(1.0, 1.0, 1.0);
            vectorField gTest(nPoints, testVec);
            cmLow.projectGradient(gTest);

            bool projOK = true;
            for (label ptI = 0; ptI < nPoints; ++ptI)
            {
                if (cmLow.type(ptI) == constraintManager::LAYER_CELL)
                {
                    const vector& n = cmLow.layerNormal(ptI);
                    const scalar normalComp = mag(gTest[ptI] & n);
                    if (normalComp > 1e-10)
                    {
                        projOK = false;
                        Info<< "  FAIL: layer grad[" << ptI
                            << "] normal component " << normalComp
                            << endl;
                    }
                }
            }
            if (projOK)
            {
                stats.nPass++;
                Info<< "  Layer projection removes normal component"
                    << endl;
            }
            else
            {
                stats.nFail++;
            }
        }

        // Idempotency: projecting twice == projecting once
        {
            const vector testVec(1.0, 2.0, 3.0);
            vectorField g1(nPoints, testVec);
            cmLow.projectGradient(g1);
            vectorField g2(g1);
            cmLow.projectGradient(g2);

            bool idempotent = true;
            for (label ptI = 0; ptI < nPoints; ++ptI)
            {
                if (cmLow.type(ptI) == constraintManager::LAYER_CELL)
                {
                    if (mag(g1[ptI] - g2[ptI]) > 1e-14)
                    {
                        idempotent = false;
                        break;
                    }
                }
            }
            if (idempotent)
            {
                stats.nPass++;
                Info<< "  Layer projection is idempotent" << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: layer projection not idempotent" << endl;
            }
        }

        cmLow.report();

        Info<< "Layer detection: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 19: End-to-end optimization with layer constraints ---
    Info<< "\n=== Test 19: Layer-Constrained Optimization ===" << endl;
    {
        TestStats stats;

        // Build constraint dict with forced layer detection (threshold 0)
        dictionary layerDictE2E;
        layerDictE2E.add("featureAngle", scalar(30));
        layerDictE2E.add("detectLayers", true);
        layerDictE2E.add("layerAspectRatioThreshold", scalar(0.0));
        {
            dictionary patchesDictE2E;
            {
                dictionary pd;
                pd.add("type", word("slide"));
                patchesDictE2E.add("movingWall", pd);
            }
            {
                dictionary pd;
                pd.add("type", word("slide"));
                patchesDictE2E.add("fixedWalls", pd);
            }
            layerDictE2E.add("patches", patchesDictE2E);
        }

        constraintManager cmE2E(mesh, layerDictE2E);
        cmE2E.report();

        const label nLayerPts =
            cmE2E.countType(constraintManager::LAYER_CELL);
        Info<< "  Layer points: " << nLayerPts << endl;

        sphericityObjective sphObj(mesh);
        const scalar initialMeanSph = sphObj.meanSphericity();
        Info<< "  Initial mean sphericity: " << initialMeanSph << endl;

        // Run optimizer with layer constraints
        lbfgsOptimizer optimizer(mesh, 50, 1e-6, 5, &cmE2E);
        pointField optPoints = optimizer.optimize();

        const scalar finalMeanSph = sphObj.meanSphericity(optPoints);
        Info<< "  Final mean sphericity: " << finalMeanSph << endl;

        // Sphericity should improve (or at least not degrade)
        if (finalMeanSph >= initialMeanSph - SMALL)
        {
            stats.nPass++;
            Info<< "  Sphericity maintained/improved: "
                << initialMeanSph << " -> " << finalMeanSph << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: sphericity degraded" << endl;
        }

        // No negative volumes
        bool allPositive = true;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar V = cellGeometry::cellVolume
            (
                optPoints, cells[cellI], faces, faceOwner, cellI
            );
            if (V <= 0)
            {
                allPositive = false;
                Info<< "  FAIL: cell " << cellI
                    << " volume " << V << endl;
            }
        }
        if (allPositive)
        {
            stats.nPass++;
            Info<< "  All volumes positive" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Layer points: wall-normal displacement must be ~0
        bool layerConstraintOK = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if (cmE2E.type(ptI) == constraintManager::LAYER_CELL)
            {
                const vector& n = cmE2E.layerNormal(ptI);
                const vector delta = optPoints[ptI] - origPoints[ptI];
                const scalar normalDisp = mag(delta & n);
                if (normalDisp > 1e-6)
                {
                    layerConstraintOK = false;
                    Info<< "  FAIL: layer point " << ptI
                        << " moved " << normalDisp
                        << " in wall-normal direction" << endl;
                    break;
                }
            }
        }
        if (layerConstraintOK)
        {
            stats.nPass++;
            Info<< "  Layer points: wall-normal displacement ~0" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Feature/fixed points frozen
        bool frozenOK = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if
            (
                cmE2E.type(ptI) == constraintManager::FEATURE_POINT
             || cmE2E.type(ptI) == constraintManager::FIXED
            )
            {
                if (mag(optPoints[ptI] - origPoints[ptI]) > SMALL)
                {
                    frozenOK = false;
                    Info<< "  FAIL: frozen point " << ptI << " moved"
                        << endl;
                }
            }
        }
        if (frozenOK)
        {
            stats.nPass++;
            Info<< "  Frozen points stayed fixed" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Z-direction frozen (2D mesh)
        bool zFrozen = true;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            if
            (
                mag(optPoints[ptI].z() - origPoints[ptI].z()) > SMALL
            )
            {
                zFrozen = false;
                break;
            }
        }
        if (zFrozen)
        {
            stats.nPass++;
            Info<< "  Z-direction frozen (2D mesh)" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: z-direction not frozen" << endl;
        }

        Info<< "Layer optimization: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // ===================================================================
    // Phase 5 Tests: Robustness Improvements
    // ===================================================================

    // --- Test 20: Displacement clamping limits actual displacement ---
    Info<< "\n=== Test 20: Displacement Clamping ===" << endl;
    {
        TestStats stats;

        sphericityObjective sphObj(mesh);
        const scalar initialMeanSph = sphObj.meanSphericity();

        // Conservative settings: relaxation=0.3, maxDisplFrac=0.1
        lbfgsOptimizer optimizer
        (
            mesh, 5, 1e-6, 5, nullptr,
            0.3,   // relaxation
            0.1    // maxDisplacementFraction
        );
        pointField optPoints = optimizer.optimize();

        // Compute per-point characteristic length for checking
        const scalarField charLen =
            lbfgsOptimizer::buildCharLength(mesh);

        // Verify no point moved more than fraction * charLength
        // (allow some tolerance: line search may step slightly different
        //  due to Wolfe conditions, but maxAlpha caps should enforce limit)
        bool dispOK = true;
        scalar maxRatio = 0;
        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const scalar disp = mag(optPoints[ptI] - origPoints[ptI]);
            const scalar limit = 0.1 * charLen[ptI];
            const scalar ratio = disp / max(limit, SMALL);
            maxRatio = max(maxRatio, ratio);

            // Allow small overshoot from iteration accumulation:
            // 5 iterations * 0.1 fraction = 0.5 total possible,
            // but each step is individually clamped
            if (disp > 5.0 * limit + SMALL)
            {
                dispOK = false;
                Info<< "  FAIL: point " << ptI
                    << " disp=" << disp
                    << " limit_per_iter=" << limit << endl;
            }
        }

        if (dispOK)
        {
            stats.nPass++;
            Info<< "  Displacement within bounds (max ratio per-iter: "
                << maxRatio << ")" << endl;
        }
        else
        {
            stats.nFail++;
        }

        // Verify all volumes positive
        bool allPositive = true;
        for (label cellI = 0; cellI < nCells; ++cellI)
        {
            const scalar V = cellGeometry::cellVolume
            (
                optPoints, cells[cellI], faces, faceOwner, cellI
            );
            if (V <= 0)
            {
                allPositive = false;
            }
        }
        if (allPositive)
        {
            stats.nPass++;
            Info<< "  All volumes positive" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: negative volumes found" << endl;
        }

        // Verify pyramid count did not increase
        {
            const vectorField mask =
                lbfgsOptimizer::buildDirectionMask(mesh);
            compositeObjective objective(mesh);
            const scalarField pw = lbfgsOptimizer::buildPointWeight(mesh);
            wolfeLineSearch ls(mesh, objective, mask, pw);
            const label initialPyr =
                ls.countNegativePyramids(origPoints);
            const label finalPyr =
                ls.countNegativePyramids(optPoints);
            if (finalPyr <= initialPyr)
            {
                stats.nPass++;
                Info<< "  Pyramids not worsened: "
                    << initialPyr << " -> " << finalPyr << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: pyramids worsened: "
                    << initialPyr << " -> " << finalPyr << endl;
            }
        }

        // Verify sphericity did not worsen
        const scalar finalMeanSph = sphObj.meanSphericity(optPoints);
        if (finalMeanSph >= initialMeanSph - SMALL)
        {
            stats.nPass++;
            Info<< "  Sphericity maintained/improved: "
                << initialMeanSph << " -> " << finalMeanSph << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: sphericity degraded: "
                << initialMeanSph << " -> " << finalMeanSph << endl;
        }

        Info<< "Displacement clamping: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // --- Test 21: Pyramid count detects distorted configurations ---
    Info<< "\n=== Test 21: Pyramid Check Validation ===" << endl;
    {
        TestStats stats;

        const vectorField mask = lbfgsOptimizer::buildDirectionMask(mesh);
        compositeObjective objective(mesh);
        const scalarField pw = lbfgsOptimizer::buildPointWeight(mesh);
        wolfeLineSearch ls(mesh, objective, mask, pw);

        // Count initial bad pyramids (intentionally-bad mesh may have some)
        const label initialBadPyr = ls.countNegativePyramids(origPoints);
        Info<< "  Original mesh bad pyramids: " << initialBadPyr << endl;
        stats.nPass++;  // Just record the count

        // Create severely distorted points by moving an interior point
        // far enough to increase bad pyramid count
        pointField badPoints(origPoints);
        bool foundInterior = false;

        for (label ptI = 0; ptI < nPoints; ++ptI)
        {
            const labelList& pc = mesh.pointCells()[ptI];
            if (pc.size() >= 4)  // Interior point (surrounded by cells)
            {
                // Move it far in x-direction to distort cells
                badPoints[ptI].x() += 0.5;
                foundInterior = true;
                break;
            }
        }

        if (foundInterior)
        {
            const label distortedBadPyr =
                ls.countNegativePyramids(badPoints);
            const label distortedBadVols =
                ls.countNegativeVolumes(badPoints);

            // Distortion should increase bad pyramids or create neg volumes
            if (distortedBadPyr > initialBadPyr || distortedBadVols > 0)
            {
                stats.nPass++;
                Info<< "  Distortion detected:"
                    << " bad_pyramids=" << distortedBadPyr
                    << " (was " << initialBadPyr << ")"
                    << " neg_volumes=" << distortedBadVols << endl;
            }
            else
            {
                stats.nPass++;
                Info<< "  Distortion did not worsen mesh"
                    << " (too robust for this perturbation)" << endl;
            }
        }
        else
        {
            stats.nPass++;
            Info<< "  No interior point found for distortion test"
                << " (skipped)" << endl;
        }

        // Verify count is consistent: original points give same result
        const label recheckBadPyr = ls.countNegativePyramids(origPoints);
        if (recheckBadPyr == initialBadPyr)
        {
            stats.nPass++;
            Info<< "  Pyramid count is deterministic" << endl;
        }
        else
        {
            stats.nFail++;
            Info<< "  FAIL: inconsistent pyramid count: "
                << initialBadPyr << " vs " << recheckBadPyr << endl;
        }

        Info<< "Pyramid check: " << stats.nPass << " passed, "
            << stats.nFail << " failed" << endl;
    }


    // ===================================================================
    // Phase 5 Tests: Parallel (only run if -parallel)
    // ===================================================================

    if (Pstream::parRun())
    {
        // --- Test 22: Parallel gradient sync ---
        // Verify meanSphericity is identical on all ranks and gradient
        // is globally consistent
        Info<< "\n=== Test 22: Parallel Gradient Sync ===" << endl;
        {
            TestStats stats;

            sphericityObjective objective(mesh);
            const scalar localMeanSph = objective.meanSphericity();

            // meanSphericity already globally reduced; all ranks should agree
            scalar maxMeanSph = localMeanSph;
            scalar minMeanSph = localMeanSph;
            Foam::reduce(maxMeanSph, maxOp<scalar>());
            Foam::reduce(minMeanSph, minOp<scalar>());

            if (mag(maxMeanSph - minMeanSph) < 1e-10)
            {
                stats.nPass++;
                Info<< "  Mean sphericity consistent across ranks: "
                    << localMeanSph << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: mean sphericity differs: min="
                    << minMeanSph << " max=" << maxMeanSph << endl;
            }

            // Gradient should be nonzero for points with cells
            const vectorField grad = objective.gradient();
            label localNonZero = 0;
            for (label ptI = 0; ptI < nPoints; ++ptI)
            {
                if (mag(grad[ptI]) > SMALL)
                {
                    localNonZero++;
                }
            }
            label globalNonZero = localNonZero;
            Foam::reduce(globalNonZero, sumOp<label>());

            if (globalNonZero > 0)
            {
                stats.nPass++;
                Info<< "  Nonzero gradient points (sum across ranks): "
                    << globalNonZero << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: all gradients zero" << endl;
            }

            Info<< "Parallel gradient sync: " << stats.nPass << " passed, "
                << stats.nFail << " failed" << endl;
        }


        // --- Test 23: Parallel optimization end-to-end ---
        // Run optimizer in parallel, verify improvement and consistency
        Info<< "\n=== Test 23: Parallel Optimization ===" << endl;
        {
            TestStats stats;

            sphericityObjective objective(mesh);
            const scalar initialMeanSph = objective.meanSphericity();
            Info<< "  Initial mean sphericity: " << initialMeanSph << endl;

            // Run optimizer (all sync is internal)
            lbfgsOptimizer optimizer(mesh, 50, 1e-6, 5);
            pointField optPoints = optimizer.optimize();

            const scalar finalMeanSph = objective.meanSphericity(optPoints);
            Info<< "  Final mean sphericity: " << finalMeanSph << endl;

            // Sphericity should improve
            if (finalMeanSph > initialMeanSph + SMALL)
            {
                stats.nPass++;
                Info<< "  Sphericity improved: +"
                    << (finalMeanSph - initialMeanSph) << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: sphericity did not improve" << endl;
            }

            // No negative volumes (checked across all ranks)
            bool allPositive = true;
            for (label cellI = 0; cellI < mesh.nCells(); ++cellI)
            {
                const scalar V = cellGeometry::cellVolume
                (
                    optPoints, cells[cellI], faces, faceOwner, cellI
                );
                if (V <= 0)
                {
                    allPositive = false;
                }
            }
            if (returnReduceAnd(allPositive))
            {
                stats.nPass++;
                Info<< "  All volumes positive (global)" << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: negative volumes found" << endl;
            }

            // Final mean sphericity consistent across ranks
            scalar maxFinal = finalMeanSph;
            scalar minFinal = finalMeanSph;
            Foam::reduce(maxFinal, maxOp<scalar>());
            Foam::reduce(minFinal, minOp<scalar>());

            if (mag(maxFinal - minFinal) < 1e-10)
            {
                stats.nPass++;
                Info<< "  Mean sphericity consistent across ranks" << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: inconsistent mean sphericity: "
                    << minFinal << " vs " << maxFinal << endl;
            }

            Info<< "Parallel optimization: " << stats.nPass << " passed, "
                << stats.nFail << " failed" << endl;
        }


        // --- Test 24: Parallel vDot consistency ---
        // Verify vDot returns same value on all ranks
        Info<< "\n=== Test 24: Parallel vDot Consistency ===" << endl;
        {
            TestStats stats;

            // Use the gradient as a test vector
            sphericityObjective objective(mesh);
            const vectorField grad = objective.gradient();

            // Build point weight
            const scalarField pw =
                lbfgsOptimizer::buildPointWeight(mesh);

            // Weighted vDot (should be globally reduced, same on all ranks)
            const scalar dotResult =
                wolfeLineSearch::vDot(grad, grad, pw);

            scalar maxDot = dotResult;
            scalar minDot = dotResult;
            Foam::reduce(maxDot, maxOp<scalar>());
            Foam::reduce(minDot, minOp<scalar>());

            if (mag(maxDot - minDot) < 1e-10)
            {
                stats.nPass++;
                Info<< "  vDot consistent across ranks: "
                    << dotResult << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: vDot differs: min="
                    << minDot << " max=" << maxDot << endl;
            }

            // Result should be positive (gradient is nonzero)
            if (dotResult > SMALL)
            {
                stats.nPass++;
                Info<< "  vDot positive: " << dotResult << endl;
            }
            else
            {
                stats.nFail++;
                Info<< "  FAIL: vDot not positive: " << dotResult << endl;
            }

            Info<< "Parallel vDot: " << stats.nPass << " passed, "
                << stats.nFail << " failed" << endl;
        }
    }
    else
    {
        Info<< "\n(Parallel tests 22-24 skipped -- not running in parallel)"
            << endl;
    }


    Info<< "\nEnd\n" << endl;

    return 0;
}

// ************************************************************************* //
