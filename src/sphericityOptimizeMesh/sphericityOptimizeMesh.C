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
#include "PstreamReduceOps.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote("Optimize mesh quality by maximizing cell sphericity");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    meshQualityReporter reporter(mesh);

    Info<< "\n=== Initial Mesh Quality ===" << endl;
    Info<< "Number of cells: "
        << returnReduce(mesh.nCells(), sumOp<label>()) << endl;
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

    // Optimizer defaults
    label maxIterations = 100;
    scalar gradientTolerance = 1e-6;
    label memoryDepth = 10;
    scalar relaxation = 1.0;
    scalar maxDisplacementFraction = 0.5;
    scalar c1 = 1e-4;
    scalar c2 = 0.9;
    label maxLineSearchIter = 20;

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

        if (dict.found("optimizer"))
        {
            const dictionary& optDict = dict.subDict("optimizer");
            maxIterations =
                optDict.getOrDefault<label>("maxIterations", 100);
            gradientTolerance =
                optDict.getOrDefault<scalar>("tolerance", 1e-6);
            memoryDepth =
                optDict.getOrDefault<label>("memoryDepth", 10);
            relaxation =
                optDict.getOrDefault<scalar>("relaxation", 1.0);
            maxDisplacementFraction =
                optDict.getOrDefault<scalar>("maxDisplacementFraction", 0.5);

            if (optDict.found("lineSearch"))
            {
                const dictionary& lsDict = optDict.subDict("lineSearch");
                c1 = lsDict.getOrDefault<scalar>("c1", 1e-4);
                c2 = lsDict.getOrDefault<scalar>("c2", 0.9);
                maxLineSearchIter =
                    lsDict.getOrDefault<label>("maxIter", 20);
            }
        }
    }

    // Run L-BFGS optimizer
    lbfgsOptimizer optimizer
    (
        mesh, maxIterations, gradientTolerance, memoryDepth,
        constraints.get(), relaxation, maxDisplacementFraction,
        c1, c2, maxLineSearchIter
    );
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
