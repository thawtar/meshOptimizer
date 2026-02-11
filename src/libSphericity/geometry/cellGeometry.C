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

#include "cellGeometry.H"

namespace Foam
{

// * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * * //

point cellGeometry::cellCentre
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces
)
{
    // Cc = (1/K) * sum(Cf_k) where Cf_k are weighted face centres (Eq. 7)
    const label nFaces = c.size();
    point centre(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        centre += faceGeometry::faceCentre(points, faces[c[fi]]);
    }

    return centre / max(scalar(nFaces), SMALL);
}


point cellGeometry::cellCentre
(
    const cell& c,
    const pointField& faceCentres
)
{
    const label nFaces = c.size();
    point centre(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        centre += faceCentres[c[fi]];
    }

    return centre / max(scalar(nFaces), SMALL);
}


tensor cellGeometry::dCellCentre_dPoint
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const label pointI
)
{
    // dCc/dP = (1/K) * sum(dCf_k/dP)
    const label nFaces = c.size();
    tensor result(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        result += faceGeometry::dFaceCentre_dPoint(points, faces[c[fi]], pointI);
    }

    return result / max(scalar(nFaces), SMALL);
}


scalar cellGeometry::cellSurface
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces
)
{
    // Eq. 4: Sc = sum(Sf_k)
    const label nFaces = c.size();
    scalar surface(0);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const face& f = faces[c[fi]];
        const point Cf = faceGeometry::faceCentre(points, f);
        surface += faceGeometry::faceArea(points, f, Cf);
    }

    return surface;
}


scalar cellGeometry::cellSurface
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const pointField& faceCentres
)
{
    const label nFaces = c.size();
    scalar surface(0);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const face& f = faces[c[fi]];
        surface += faceGeometry::faceArea(points, f, faceCentres[c[fi]]);
    }

    return surface;
}


vector cellGeometry::dCellSurface_dPoint
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const label pointI
)
{
    // dSc/dP = sum(dSf_k/dP) using full chain rule (Eq. 6)
    const label nFaces = c.size();
    vector result(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const face& f = faces[c[fi]];
        const point Cf = faceGeometry::faceCentre(points, f);
        const tensor dCf_dP =
            faceGeometry::dFaceCentre_dPoint(points, f, pointI);

        result += faceGeometry::dFaceArea_dPoint(points, f, Cf, dCf_dP, pointI);
    }

    return result;
}


vector cellGeometry::dCellSurface_dPoint
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const label pointI,
    const pointField& faceCentres
)
{
    const label nFaces = c.size();
    vector result(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const face& f = faces[c[fi]];
        const tensor dCf_dP =
            faceGeometry::dFaceCentre_dPoint(points, f, pointI);

        result += faceGeometry::dFaceArea_dPoint
        (
            points, f, faceCentres[c[fi]], dCf_dP, pointI
        );
    }

    return result;
}


scalar cellGeometry::cellVolume
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const labelList& faceOwner,
    const label cellI
)
{
    // Eq. 9: Vc = sum(Vp_k)
    // Face points are stored CCW from the owner side. For cells that
    // are the neighbour of a face, the cross product in pyramidVolume
    // has the wrong sign. Multiply by -1 to correct.
    const label nFaces = c.size();

    // First compute cell centre (winding-invariant)
    const point Cc = cellCentre(points, c, faces);

    scalar vol(0);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const label fI = c[fi];
        const face& f = faces[fI];
        const point Cf = faceGeometry::faceCentre(points, f);
        const scalar sign = (faceOwner[fI] == cellI) ? 1.0 : -1.0;
        vol += sign * faceGeometry::pyramidVolume(points, f, Cf, Cc);
    }

    return vol;
}


scalar cellGeometry::cellVolume
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const labelList& faceOwner,
    const label cellI,
    const pointField& faceCentres
)
{
    const label nFaces = c.size();
    const point Cc = cellCentre(c, faceCentres);

    scalar vol(0);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const label fI = c[fi];
        const face& f = faces[fI];
        const scalar sign = (faceOwner[fI] == cellI) ? 1.0 : -1.0;
        vol += sign * faceGeometry::pyramidVolume
        (
            points, f, faceCentres[fI], Cc
        );
    }

    return vol;
}


vector cellGeometry::dCellVolume_dPoint
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const labelList& faceOwner,
    const label cellI,
    const label pointI
)
{
    // dVc/dP = sum(sign_k * dVp_k/dP) with chain rule through Cf_k and Cc
    // Sign correction for neighbour faces (same as cellVolume)
    const label nFaces = c.size();

    // Compute cell centre and its derivative (winding-invariant)
    const point Cc = cellCentre(points, c, faces);
    const tensor dCc_dP = dCellCentre_dPoint(points, c, faces, pointI);

    vector result(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const label fI = c[fi];
        const face& f = faces[fI];
        const point Cf = faceGeometry::faceCentre(points, f);
        const tensor dCf_dP =
            faceGeometry::dFaceCentre_dPoint(points, f, pointI);

        const scalar sign = (faceOwner[fI] == cellI) ? 1.0 : -1.0;

        result += sign * faceGeometry::dPyramidVolume_dPoint
        (
            points, f, Cf, Cc, dCf_dP, dCc_dP, pointI
        );
    }

    return result;
}


vector cellGeometry::dCellVolume_dPoint
(
    const UList<point>& points,
    const cell& c,
    const faceList& faces,
    const labelList& faceOwner,
    const label cellI,
    const label pointI,
    const pointField& faceCentres
)
{
    const label nFaces = c.size();

    const point Cc = cellCentre(c, faceCentres);
    const tensor dCc_dP = dCellCentre_dPoint(points, c, faces, pointI);

    vector result(Zero);

    for (label fi = 0; fi < nFaces; ++fi)
    {
        const label fI = c[fi];
        const face& f = faces[fI];
        const tensor dCf_dP =
            faceGeometry::dFaceCentre_dPoint(points, f, pointI);

        const scalar sign = (faceOwner[fI] == cellI) ? 1.0 : -1.0;

        result += sign * faceGeometry::dPyramidVolume_dPoint
        (
            points, f, faceCentres[fI], Cc, dCf_dP, dCc_dP, pointI
        );
    }

    return result;
}


scalarField cellGeometry::computeAllCellVolumes
(
    const UList<point>& points,
    const cellList& cells,
    const faceList& faces,
    const labelList& faceOwner,
    const label nCells,
    const pointField& faceCentres
)
{
    scalarField volumes(nCells);

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        volumes[cellI] = cellVolume
        (
            points, cells[cellI], faces, faceOwner, cellI, faceCentres
        );
    }

    return volumes;
}


scalarField cellGeometry::computeAllCellSurfaces
(
    const UList<point>& points,
    const cellList& cells,
    const faceList& faces,
    const label nCells,
    const pointField& faceCentres
)
{
    scalarField surfaces(nCells);

    for (label cellI = 0; cellI < nCells; ++cellI)
    {
        surfaces[cellI] = cellSurface
        (
            points, cells[cellI], faces, faceCentres
        );
    }

    return surfaces;
}

}
// ************************************************************************* //
