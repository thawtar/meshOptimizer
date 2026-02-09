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
    Sphericity-based mesh quality optimizer.
    Repositions mesh vertices to maximize cell sphericity using L-BFGS
    optimization with Wolfe line search and volume safeguard.

    Reads optional system/sphericityOptimizeDict for constraints configuration.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "lbfgsOptimizer.H"
#include "constraintManager.H"
#include "meshQualityReporter.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote("Optimize mesh quality by maximizing cell sphericity");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    meshQualityReporter reporter(mesh);

    Info<< "\n=== Initial Mesh Quality ===" << endl;
    Info<< "Number of cells: " << mesh.nCells() << endl;
    Info<< "Number of points: " << mesh.nPoints() << endl;
    reporter.reportSphericity();
    reporter.reportVolumes();

    // Read optional optimization dictionary
    autoPtr<constraintManager> constraints;

    IOobject dictIO
    (
        "sphericityOptimizeDict",
        runTime.system(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    );

    if (dictIO.typeHeaderOk<IOdictionary>(true))
    {
        IOdictionary dict(dictIO);

        if (dict.found("constraints"))
        {
            constraints.reset
            (
                new constraintManager(mesh, dict.subDict("constraints"))
            );
            constraints->report();
        }
    }

    // Run L-BFGS optimizer
    lbfgsOptimizer optimizer(mesh, 100, 1e-6, 10, constraints.get());
    pointField optimizedPoints = optimizer.optimize();

    // Move mesh to optimized positions
    mesh.movePoints(optimizedPoints);

    Info<< "\n=== Final Mesh Quality ===" << endl;
    reporter.reportSphericity();
    reporter.reportVolumes();

    // Write optimized mesh to new time directory
    ++runTime;
    mesh.setInstance(runTime.timeName());
    mesh.write();

    Info<< "\nEnd\n" << endl;

    return 0;
}

// ************************************************************************* //
