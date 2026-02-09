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
    const labelListList& pointCells = mesh_.pointCells();

    forAll(grad, ptI)
    {
        if (!isLayerPoint_[ptI]) continue;

        const labelList& pc = pointCells[ptI];
        const label M = pc.size();
        if (M == 0) continue;

        // Average sphericity of cells around this point
        scalar avgSph = 0;
        for (label ci = 0; ci < M; ++ci)
        {
            avgSph += sphObj_.cellSphericity(pc[ci], points);
        }
        avgSph /= scalar(M);

        // Volume deviation and its gradient
        const scalar vdev = vdevObj_.volumeDeviation(ptI, points);
        const vector dvdev =
            vdevObj_.dVolumeDeviation_dPoint(ptI, points);

        // Eq. 17: grad[ptI] already contains G_P = (1/M)*sum(dSph_n/dP)
        grad[ptI] = grad[ptI] * (1.0 - vdev) - avgSph * dvdev;
    }

    return grad;
}

}
// ************************************************************************* //
