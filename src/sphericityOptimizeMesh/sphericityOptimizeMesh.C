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
    Phase 1 stub: reports mesh quality and sphericity values.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "sphericityObjective.H"

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::addNote("Optimize mesh quality by maximizing cell sphericity");

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    sphericityObjective objective(mesh);

    Info<< "\n=== Mesh Quality Report ===" << endl;
    Info<< "Number of cells: " << mesh.nCells() << endl;
    Info<< "Number of points: " << mesh.nPoints() << endl;
    Info<< "Mean sphericity: " << objective.meanSphericity() << endl;

    for (label cellI = 0; cellI < mesh.nCells(); ++cellI)
    {
        Info<< "  Cell " << cellI
            << "  Sph=" << objective.cellSphericity(cellI) << endl;
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}

// ************************************************************************* //
