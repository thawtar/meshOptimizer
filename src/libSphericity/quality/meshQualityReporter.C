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

\*---------------------------------------------------------------------------*/

#include "meshQualityReporter.H"
#include "cellGeometry.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

meshQualityReporter::meshQualityReporter(const polyMesh& mesh)
:
    mesh_(mesh),
    objective_(mesh)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void meshQualityReporter::reportSphericity() const
{
    reportSphericity(mesh_.points());
}


void meshQualityReporter::reportSphericity(const pointField& points) const
{
    const label nCells = mesh_.nCells();
    scalar minSph = GREAT;
    scalar maxSph = -GREAT;
    scalar sumSph = 0;

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        const scalar sph = objective_.cellSphericity(cellI, points);
        minSph = min(minSph, sph);
        maxSph = max(maxSph, sph);
        sumSph += sph;
    }

    Info<< "  Sphericity: min=" << minSph
        << " max=" << maxSph
        << " mean=" << sumSph / max(scalar(nCells), SMALL) << endl;
}


void meshQualityReporter::reportVolumes() const
{
    reportVolumes(mesh_.points());
}


void meshQualityReporter::reportVolumes(const pointField& points) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();
    const label nCells = mesh_.nCells();

    scalar minVol = GREAT;
    scalar maxVol = -GREAT;
    label negCount = 0;

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        const scalar V = cellGeometry::cellVolume
        (
            points, cells[cellI], faces, faceOwner, cellI
        );
        minVol = min(minVol, V);
        maxVol = max(maxVol, V);
        if (V <= 0)
        {
            negCount++;
        }
    }

    Info<< "  Volume: min=" << minVol
        << " max=" << maxVol
        << " negative=" << negCount << endl;
}


scalar meshQualityReporter::minSphericity() const
{
    return minSphericity(mesh_.points());
}


scalar meshQualityReporter::maxSphericity() const
{
    return maxSphericity(mesh_.points());
}


scalar meshQualityReporter::minSphericity(const pointField& points) const
{
    scalar result = GREAT;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        result = min(result, objective_.cellSphericity(cellI, points));
    }
    return result;
}


scalar meshQualityReporter::maxSphericity(const pointField& points) const
{
    scalar result = -GREAT;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        result = max(result, objective_.cellSphericity(cellI, points));
    }
    return result;
}


scalar meshQualityReporter::minVolume() const
{
    return minVolume(mesh_.points());
}


scalar meshQualityReporter::minVolume(const pointField& points) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    scalar result = GREAT;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        result = min
        (
            result,
            cellGeometry::cellVolume(points, cells[cellI], faces, faceOwner, cellI)
        );
    }
    return result;
}


label meshQualityReporter::negativeVolumeCount() const
{
    return negativeVolumeCount(mesh_.points());
}


label meshQualityReporter::negativeVolumeCount
(
    const pointField& points
) const
{
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    label count = 0;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        if (cellGeometry::cellVolume(points, cells[cellI], faces, faceOwner, cellI) <= 0)
        {
            count++;
        }
    }
    return count;
}

}
// ************************************************************************* //
