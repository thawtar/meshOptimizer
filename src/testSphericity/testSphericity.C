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

    Phase 2 tests (7-10): L-BFGS optimizer, Wolfe line search, direction
    mask, and mesh quality reporter verification.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "faceGeometry.H"
#include "cellGeometry.H"
#include "sphericityObjective.H"
#include "lbfgsOptimizer.H"
#include "wolfeLineSearch.H"
#include "meshQualityReporter.H"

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
                        origPoints, c, faces, ptI
                    );

                vector dV_numerical(Zero);
                for (label comp = 0; comp < 3; ++comp)
                {
                    pointField ptsPlus(origPoints);
                    pointField ptsMinus(origPoints);
                    ptsPlus[ptI][comp] += eps;
                    ptsMinus[ptI][comp] -= eps;

                    const scalar volPlus =
                        cellGeometry::cellVolume(ptsPlus, c, faces);
                    const scalar volMinus =
                        cellGeometry::cellVolume(ptsMinus, c, faces);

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
        sphericityObjective objective(mesh);
        wolfeLineSearch lineSearch(mesh, objective, mask);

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
        sphericityObjective objective(mesh);
        wolfeLineSearch lineSearch(mesh, objective, mask);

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

            if (lineSearch.allVolumesPositive(xNew))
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
                optimizedPoints, cells[cellI], faces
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
                origPoints, cells[cellI], faces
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


    Info<< "\nEnd\n" << endl;

    return 0;
}

// ************************************************************************* //
