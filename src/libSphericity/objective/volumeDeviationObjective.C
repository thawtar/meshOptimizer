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

}
// ************************************************************************* //
