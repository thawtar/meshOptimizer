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

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "faceGeometry.H"
#include "cellGeometry.H"
#include "sphericityObjective.H"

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

    Info<< "\nEnd\n" << endl;

    return 0;
}

// ************************************************************************* //
