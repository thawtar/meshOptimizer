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

#include "volumeDeviationObjective.H"
#include "cellGeometry.H"
#include "faceGeometry.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

volumeDeviationObjective::volumeDeviationObjective(const polyMesh& mesh)
:
    mesh_(mesh)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar volumeDeviationObjective::volumeDeviation(label ptI) const
{
    return volumeDeviation(ptI, mesh_.points());
}


scalar volumeDeviationObjective::volumeDeviation
(
    label ptI,
    const UList<point>& points
) const
{
    // Eq. 14: V_dev(P) = (1/M) * sum( ((Vi - Vbar) / Vbar)^2 )

    const labelList& pc = mesh_.pointCells()[ptI];
    const label M = pc.size();
    if (M == 0) return 0;

    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();
    const labelList& faceOwner = mesh_.faceOwner();

    // Compute cell volumes and mean
    scalar Vbar = 0;
    scalarList Vi(M);
    for (label ci = 0; ci < M; ++ci)
    {
        Vi[ci] = cellGeometry::cellVolume
        (
            points, cells[pc[ci]], faces, faceOwner, pc[ci]
        );
        Vbar += Vi[ci];
    }
    Vbar /= scalar(M);

    if (Vbar <= SMALL) return 0;

    scalar vdev = 0;
    for (label ci = 0; ci < M; ++ci)
    {
        const scalar u = (Vi[ci] - Vbar) / Vbar;
        vdev += u * u;
    }

    return vdev / scalar(M);
}


vector volumeDeviationObjective::dVolumeDeviation_dPoint(label ptI) const
{
    return dVolumeDeviation_dPoint(ptI, mesh_.points());
}


vector volumeDeviationObjective::dVolumeDeviation_dPoint
(
    label ptI,
    const UList<point>& points
) const
{
    // Full derivative of V_dev w.r.t. point P:
    //
    //   dV_dev/dP = (2/(M*Vbar^2)) * sum((Vi - Vbar) * dVi/dP)
    //             - 2 * V_dev * dVbar/dP / Vbar
    //
    // The first term matches paper Eq. 15 (which treats Vbar as constant).
    // The second term corrects for Vbar depending on P.
    // This correction is proportional to V_dev, so it vanishes as cells
    // approach uniform volume (where V_dev → 0).

    const labelList& pc = mesh_.pointCells()[ptI];
    const label M = pc.size();
    if (M == 0) return vector(Zero);

    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();
    const labelList& faceOwner = mesh_.faceOwner();

    // Compute volumes, volume derivatives, and mean volume
    scalarList Vi(M);
    List<vector> dVi(M);
    scalar Vbar = 0;
    vector dVbar(Zero);

    for (label ci = 0; ci < M; ++ci)
    {
        Vi[ci] = cellGeometry::cellVolume
        (
            points, cells[pc[ci]], faces, faceOwner, pc[ci]
        );
        dVi[ci] = cellGeometry::dCellVolume_dPoint
        (
            points, cells[pc[ci]], faces, faceOwner, pc[ci], ptI
        );
        Vbar += Vi[ci];
        dVbar += dVi[ci];
    }
    Vbar /= scalar(M);
    dVbar /= scalar(M);

    if (Vbar <= SMALL) return vector(Zero);

    const scalar Vbar2 = Vbar * Vbar;

    // Paper term (Eq. 15): (2/(M*Vbar^2)) * sum((Vi - Vbar) * dVi/dP)
    vector term1(Zero);
    scalar vdev = 0;
    for (label ci = 0; ci < M; ++ci)
    {
        const scalar diff = Vi[ci] - Vbar;
        term1 += diff * dVi[ci];
        vdev += (diff * diff) / Vbar2;
    }
    vdev /= scalar(M);
    term1 *= 2.0 / (scalar(M) * Vbar2);

    // Correction term: -2 * V_dev * dVbar/dP / Vbar
    const vector term2 = (2.0 * vdev / Vbar) * dVbar;

    return term1 - term2;
}


scalarField volumeDeviationObjective::allVolumeDeviations
(
    const UList<point>& points
) const
{
    // Batch V_dev: accumulate sumVi, sumVi2, countM per point, sync, compute
    // V_dev = sumVi2/(M*Vbar^2) - 1  where Vbar = sumVi/M

    const label nPoints = mesh_.nPoints();
    const labelListList& pointCells = mesh_.pointCells();
    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();
    const labelList& faceOwner = mesh_.faceOwner();

    // Pre-compute all face centres and cell volumes once
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, faces, mesh_.nFaces()
    );
    const scalarField cellVols = cellGeometry::computeAllCellVolumes
    (
        points, cells, faces, faceOwner, mesh_.nCells(), faceCentres
    );

    scalarField sumVi(nPoints, 0);
    scalarField sumVi2(nPoints, 0);
    labelList countM(nPoints, 0);

    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const labelList& pc = pointCells[ptI];
        for (const label cellI : pc)
        {
            const scalar V = cellVols[cellI];
            sumVi[ptI] += V;
            sumVi2[ptI] += V * V;
        }
        countM[ptI] = pc.size();
    }

    syncTools::syncPointList(mesh_, sumVi, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh_, sumVi2, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh_, countM, plusEqOp<label>(), label(0));

    scalarField result(nPoints, 0);
    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const label M = countM[ptI];
        if (M == 0) continue;

        const scalar Vbar = sumVi[ptI] / scalar(M);
        if (Vbar <= SMALL) continue;

        const scalar Vbar2 = Vbar * Vbar;
        result[ptI] = sumVi2[ptI] / (scalar(M) * Vbar2) - 1.0;
    }

    return result;
}


vectorField volumeDeviationObjective::allDVolumeDeviation_dPoint
(
    const UList<point>& points
) const
{
    // Batch dV_dev/dP: accumulate 5 quantities per point, sync, compute
    // term1 = (2/(M*Vbar^2)) * (sumViDVi - Vbar*sumDVi)
    // term2 = (2*V_dev/Vbar) * (sumDVi/M)
    // result = term1 - term2

    const label nPoints = mesh_.nPoints();
    const labelListList& pointCells = mesh_.pointCells();
    const faceList& faces = mesh_.faces();
    const cellList& cells = mesh_.cells();
    const labelList& faceOwner = mesh_.faceOwner();

    // Pre-compute all face centres and cell volumes once
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, faces, mesh_.nFaces()
    );
    const scalarField cellVols = cellGeometry::computeAllCellVolumes
    (
        points, cells, faces, faceOwner, mesh_.nCells(), faceCentres
    );

    scalarField sumVi(nPoints, 0);
    scalarField sumVi2(nPoints, 0);
    vectorField sumDVi(nPoints, vector(Zero));
    vectorField sumViDVi(nPoints, vector(Zero));
    labelList countM(nPoints, 0);

    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const labelList& pc = pointCells[ptI];
        for (const label cellI : pc)
        {
            const scalar V = cellVols[cellI];
            const vector dV = cellGeometry::dCellVolume_dPoint
            (
                points, cells[cellI], faces, faceOwner, cellI, ptI,
                faceCentres
            );

            sumVi[ptI] += V;
            sumVi2[ptI] += V * V;
            sumDVi[ptI] += dV;
            sumViDVi[ptI] += V * dV;
        }
        countM[ptI] = pc.size();
    }

    syncTools::syncPointList(mesh_, sumVi, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh_, sumVi2, plusEqOp<scalar>(), scalar(0));
    syncTools::syncPointList(mesh_, sumDVi, plusEqOp<vector>(), vector(Zero));
    syncTools::syncPointList(mesh_, sumViDVi, plusEqOp<vector>(), vector(Zero));
    syncTools::syncPointList(mesh_, countM, plusEqOp<label>(), label(0));

    vectorField result(nPoints, vector(Zero));
    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const label M = countM[ptI];
        if (M == 0) continue;

        const scalar Vbar = sumVi[ptI] / scalar(M);
        if (Vbar <= SMALL) continue;

        const scalar Vbar2 = Vbar * Vbar;

        // V_dev = sumVi2/(M*Vbar^2) - 1
        const scalar vdev = sumVi2[ptI] / (scalar(M) * Vbar2) - 1.0;

        // dVbar/dP = sumDVi/M
        const vector dVbar = sumDVi[ptI] / scalar(M);

        // term1 = (2/(M*Vbar^2)) * (sumViDVi - Vbar*sumDVi)
        const vector term1 =
            (2.0 / (scalar(M) * Vbar2))
          * (sumViDVi[ptI] - Vbar * sumDVi[ptI]);

        // term2 = (2*V_dev/Vbar) * dVbar
        const vector term2 = (2.0 * vdev / Vbar) * dVbar;

        result[ptI] = term1 - term2;
    }

    return result;
}

}
// ************************************************************************* //
