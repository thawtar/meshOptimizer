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
#include "faceGeometry.H"
#include "mathematicalConstants.H"
#include "syncTools.H"
#include "PstreamReduceOps.H"

namespace Foam
{

// * * * * * * * * * * * * * Static Data Members  * * * * * * * * * * * * * //

const scalar sphericityObjective::coeff_ =
    pow(6.0, 1.0/3.0) * pow(constant::mathematical::pi, 1.0/6.0);


// * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * * //

sphericityObjective::sphericityObjective(const polyMesh& mesh)
:
    mesh_(mesh)
{}


// * * * * * * * * * * * * Private Member Functions * * * * * * * * * * * * //

scalar sphericityObjective::cellSphericity_
(
    const label cellI,
    const UList<point>& points,
    const pointField& faceCentres
) const
{
    const cell& c = mesh_.cells()[cellI];
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    const scalar V = cellGeometry::cellVolume
    (
        points, c, faces, faceOwner, cellI, faceCentres
    );
    const scalar S = cellGeometry::cellSurface(points, c, faces, faceCentres);

    if (V <= SMALL || S <= SMALL)
    {
        return 0;
    }

    // Sph = coeff * V^(1/3) / S^(1/2)  where coeff = 6^(1/3) * pi^(1/6)
    return coeff_ * pow(V, 1.0/3.0) / max(sqrt(S), SMALL);
}


vector sphericityObjective::dSphericity_dPoint_
(
    const label cellI,
    const label pointI,
    const UList<point>& points,
    const pointField& faceCentres
) const
{
    const cell& c = mesh_.cells()[cellI];
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    const scalar V = cellGeometry::cellVolume
    (
        points, c, faces, faceOwner, cellI, faceCentres
    );
    const scalar S = cellGeometry::cellSurface(points, c, faces, faceCentres);

    return dSphericity_dPoint_(cellI, pointI, points, faceCentres, V, S);
}


vector sphericityObjective::dSphericity_dPoint_
(
    const label cellI,
    const label pointI,
    const UList<point>& points,
    const pointField& faceCentres,
    scalar V,
    scalar S
) const
{
    if (V <= SMALL || S <= SMALL)
    {
        return vector(Zero);
    }

    const cell& c = mesh_.cells()[cellI];
    const faceList& faces = mesh_.faces();
    const labelList& faceOwner = mesh_.faceOwner();

    const vector dS = cellGeometry::dCellSurface_dPoint
    (
        points, c, faces, pointI, faceCentres
    );
    const vector dV = cellGeometry::dCellVolume_dPoint
    (
        points, c, faces, faceOwner, cellI, pointI, faceCentres
    );

    const scalar Vcbrt = pow(V, 1.0/3.0);
    const scalar Vsqrt3 = pow(V, 2.0/3.0);
    const scalar Ssqrt = sqrt(S);
    const scalar S32 = S * Ssqrt;

    const vector term1 = -(coeff_ * Vcbrt / (2.0 * S32)) * dS;
    const vector term2 = (coeff_ / (3.0 * Ssqrt * Vsqrt3)) * dV;

    return term1 + term2;
}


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

    return coeff_ * pow(V, 1.0/3.0) / max(sqrt(S), SMALL);
}


scalar sphericityObjective::cellSphericity
(
    const label cellI,
    const UList<point>& points,
    const pointField& faceCentres
) const
{
    return cellSphericity_(cellI, points, faceCentres);
}


scalar sphericityObjective::meanSphericity() const
{
    return meanSphericity(mesh_.points());
}


scalar sphericityObjective::meanSphericity(const UList<point>& points) const
{
    const label nCells = mesh_.nCells();

    // Pre-compute all face centres, cell volumes, and cell surfaces once
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, mesh_.faces(), mesh_.nFaces()
    );
    const scalarField cellVols = cellGeometry::computeAllCellVolumes
    (
        points, mesh_.cells(), mesh_.faces(), mesh_.faceOwner(),
        nCells, faceCentres
    );
    const scalarField cellSurfs = cellGeometry::computeAllCellSurfaces
    (
        points, mesh_.cells(), mesh_.faces(),
        nCells, faceCentres
    );

    scalar total(0);

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        const scalar V = cellVols[cellI];
        const scalar S = cellSurfs[cellI];

        if (V > SMALL && S > SMALL)
        {
            total += coeff_ * pow(V, 1.0/3.0) / max(sqrt(S), SMALL);
        }
    }

    Foam::reduce(total, sumOp<scalar>());
    label globalNCells = nCells;
    Foam::reduce(globalNCells, sumOp<label>());

    return total / max(scalar(globalNCells), SMALL);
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

    const scalar Vcbrt = pow(V, 1.0/3.0);
    const scalar Vsqrt3 = pow(V, 2.0/3.0);
    const scalar Ssqrt = sqrt(S);
    const scalar S32 = S * Ssqrt;

    // Term 1: -(coeff * V^(1/3) * dS) / (2 * S^(3/2))
    const vector term1 = -(coeff_ * Vcbrt / (2.0 * S32)) * dS;

    // Term 2: (coeff * dV) / (3 * sqrt(S) * V^(2/3))
    const vector term2 = (coeff_ / (3.0 * Ssqrt * Vsqrt3)) * dV;

    return term1 + term2;
}


vectorField sphericityObjective::gradient() const
{
    return gradient(mesh_.points());
}


vectorField sphericityObjective::gradient(const UList<point>& points) const
{
    // Eq. 2: G_P = (1/M) * sum(dSph_n / dP) for all cells around point P
    // Parallel: accumulate raw sums, sync, then divide by global M

    const label nPoints = mesh_.nPoints();
    const label nCells = mesh_.nCells();
    vectorField gradSum(nPoints, vector(Zero));
    labelList pointCellCount(nPoints, 0);

    const labelListList& pointCells = mesh_.pointCells();

    // Pre-compute all face centres, cell volumes, and cell surfaces once
    const pointField faceCentres = faceGeometry::computeAllFaceCentres
    (
        points, mesh_.faces(), mesh_.nFaces()
    );
    const scalarField cellVols = cellGeometry::computeAllCellVolumes
    (
        points, mesh_.cells(), mesh_.faces(), mesh_.faceOwner(),
        nCells, faceCentres
    );
    const scalarField cellSurfs = cellGeometry::computeAllCellSurfaces
    (
        points, mesh_.cells(), mesh_.faces(),
        nCells, faceCentres
    );

    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        const labelList& pc = pointCells[ptI];

        for (label ci = 0; ci < pc.size(); ++ci)
        {
            gradSum[ptI] += dSphericity_dPoint_
            (
                pc[ci], ptI, points, faceCentres,
                cellVols[pc[ci]], cellSurfs[pc[ci]]
            );
        }
        pointCellCount[ptI] = pc.size();
    }

    // Sync partial sums across processor boundaries
    syncTools::syncPointList
    (
        mesh_, gradSum, plusEqOp<vector>(), vector(Zero)
    );
    syncTools::syncPointList
    (
        mesh_, pointCellCount, plusEqOp<label>(), label(0)
    );

    // Divide by global M
    vectorField grad(nPoints, vector(Zero));
    for (label ptI = 0; ptI < nPoints; ++ptI)
    {
        if (pointCellCount[ptI] > 0)
        {
            grad[ptI] = gradSum[ptI] / scalar(pointCellCount[ptI]);
        }
    }

    return grad;
}

}
// ************************************************************************* //
