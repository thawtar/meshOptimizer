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

#include "compositeObjective.H"
#include "faceGeometry.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

compositeObjective::compositeObjective(const polyMesh& mesh)
:
    mesh_(mesh),
    sphObj_(mesh),
    vdevObj_(mesh),
    isLayerPoint_(mesh.nPoints(), false),
    hasLayers_(false)
{}


compositeObjective::compositeObjective
(
    const polyMesh& mesh,
    const boolList& isLayerPoint
)
:
    mesh_(mesh),
    sphObj_(mesh),
    vdevObj_(mesh),
    isLayerPoint_(isLayerPoint),
    hasLayers_(false)
{
    forAll(isLayerPoint_, i)
    {
        if (isLayerPoint_[i])
        {
            hasLayers_ = true;
            break;
        }
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar compositeObjective::meanSphericity() const
{
    return sphObj_.meanSphericity();
}


scalar compositeObjective::meanSphericity(const UList<point>& points) const
{
    return sphObj_.meanSphericity(points);
}


vectorField compositeObjective::gradient() const
{
    return gradient(mesh_.points());
}


vectorField compositeObjective::gradient(const UList<point>& points) const
{
    // Base sphericity gradient (Eq. 2) for all points
    vectorField grad = sphObj_.gradient(points);

    if (!hasLayers_) return grad;

    // For layer points, apply composite formula (Eq. 17):
    //   dF_obj/dP = dSph/dP * (1 - V_dev) - avgSph * dV_dev/dP

    // Pre-compute all face centres once for layer point sphericity lookups
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, mesh_.faces(), mesh_.nFaces()
    );

    // Compute per-point average sphericity: accumulate, sync, divide
    const label nPoints = mesh_.nPoints();
    const labelListList& pointCells = mesh_.pointCells();

    scalarField sphSum(nPoints, 0);
    labelList sphCount(nPoints, 0);

    forAll(isLayerPoint_, ptI)
    {
        if (!isLayerPoint_[ptI]) continue;

        const labelList& pc = pointCells[ptI];
        for (label ci = 0; ci < pc.size(); ++ci)
        {
            sphSum[ptI] += sphObj_.cellSphericity
            (
                pc[ci], points, faceCentres
            );
        }
        sphCount[ptI] = pc.size();
    }

    syncTools::syncPointList
    (
        mesh_, sphSum, plusEqOp<scalar>(), scalar(0)
    );
    syncTools::syncPointList
    (
        mesh_, sphCount, plusEqOp<label>(), label(0)
    );

    // Batch volume deviation and gradient (already parallel-safe)
    const scalarField allVdev = vdevObj_.allVolumeDeviations(points);
    const vectorField allDvdev = vdevObj_.allDVolumeDeviation_dPoint(points);

    forAll(grad, ptI)
    {
        if (!isLayerPoint_[ptI]) continue;
        if (sphCount[ptI] == 0) continue;

        const scalar avgSph = sphSum[ptI] / scalar(sphCount[ptI]);

        // Eq. 17: grad[ptI] already contains G_P = (1/M)*sum(dSph_n/dP)
        grad[ptI] =
            grad[ptI] * (1.0 - allVdev[ptI]) - avgSph * allDvdev[ptI];
    }

    return grad;
}

}
// ************************************************************************* //
