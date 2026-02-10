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

#include "sphericityObjective.H"
#include "cellGeometry.H"
#include "mathematicalConstants.H"

namespace Foam
{

// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

sphericityObjective::sphericityObjective(const polyMesh& mesh)
:
    mesh_(mesh)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar sphericityObjective::cellSphericity(const label cellI) const
{
    return cellSphericity(cellI, mesh_.points());
}


scalar sphericityObjective::cellSphericity
(
    const label cellI,
    const UList<point>& points
) const
{
    // Eq. 1: Sph = (6*V/pi)^(1/3) / (S/pi)^(1/2)

    const cell& c = mesh_.cells()[cellI];
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    const scalar V = cellGeometry::cellVolume(points, c, faces, faceOwner, cellI);
    const scalar S = cellGeometry::cellSurface(points, c, faces);

    if (V <= SMALL || S <= SMALL)
    {
        return 0;
    }

    const scalar pi = constant::mathematical::pi;
    const scalar numerator = pow(6.0 * V / pi, 1.0/3.0);
    const scalar denominator = sqrt(S / pi);

    return numerator / max(denominator, SMALL);
}


scalar sphericityObjective::meanSphericity() const
{
    return meanSphericity(mesh_.points());
}


scalar sphericityObjective::meanSphericity(const UList<point>& points) const
{
    const label nCells = mesh_.nCells();
    scalar total(0);

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        total += cellSphericity(cellI, points);
    }

    return total / max(scalar(nCells), SMALL);
}


vector sphericityObjective::dSphericity_dPoint
(
    const label cellI,
    const label pointI
) const
{
    return dSphericity_dPoint(cellI, pointI, mesh_.points());
}


vector sphericityObjective::dSphericity_dPoint
(
    const label cellI,
    const label pointI,
    const UList<point>& points
) const
{
    // Eq. 3:
    // dSph/dP = -(6^(1/3) * pi^(1/6) * V^(1/3) * S'(P)) / (2 * S^(3/2))
    //          + (6^(1/3) * pi^(1/6) * V'(P)) / (3 * sqrt(S) * V^(2/3))

    const cell& c = mesh_.cells()[cellI];
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    const scalar V = cellGeometry::cellVolume(points, c, faces, faceOwner, cellI);
    const scalar S = cellGeometry::cellSurface(points, c, faces);

    if (V <= SMALL || S <= SMALL)
    {
        return vector(Zero);
    }

    const vector dS = cellGeometry::dCellSurface_dPoint(points, c, faces, pointI);
    const vector dV = cellGeometry::dCellVolume_dPoint(points, c, faces, faceOwner, cellI, pointI);

    const scalar pi = constant::mathematical::pi;
    const scalar sixCbrt = pow(6.0, 1.0/3.0);
    const scalar piSixth = pow(pi, 1.0/6.0);
    const scalar coeff = sixCbrt * piSixth;

    const scalar Vcbrt = pow(V, 1.0/3.0);
    const scalar Vsqrt3 = pow(V, 2.0/3.0);
    const scalar Ssqrt = sqrt(S);
    const scalar S32 = S * Ssqrt;

    // Term 1: -(coeff * V^(1/3) * dS) / (2 * S^(3/2))
    const vector term1 = -(coeff * Vcbrt / (2.0 * S32)) * dS;

    // Term 2: (coeff * dV) / (3 * sqrt(S) * V^(2/3))
    const vector term2 = (coeff / (3.0 * Ssqrt * Vsqrt3)) * dV;

    return term1 + term2;
}


vectorField sphericityObjective::gradient() const
{
    return gradient(mesh_.points());
}


vectorField sphericityObjective::gradient(const UList<point>& points) const
{
    // Eq. 2: G_P = (1/M) * sum(dSph_n / dP) for all cells around point P

    const label nPoints = mesh_.nPoints();
    vectorField grad(nPoints, vector(Zero));

    const labelListList& pointCells = mesh_.pointCells();

    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const labelList& pc = pointCells[ptI];
        const label M = pc.size();

        if (M == 0)
        {
            continue;
        }

        vector sum(Zero);
        for (label ci = 0; ci < M; ++ci)
        {
            sum += dSphericity_dPoint(pc[ci], ptI, points);
        }

        grad[ptI] = sum / scalar(M);
    }

    return grad;
}

}
// ************************************************************************* //
