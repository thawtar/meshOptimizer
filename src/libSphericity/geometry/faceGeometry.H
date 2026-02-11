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
    This file is part of meshOptimizer, a sphericity-based mesh quality
    optimizer for OpenFOAM.

Description
    Face-level geometric computations for the sphericity mesh optimizer.

    Implements:
      - Weighted edge-centre face centre (Eq. 7)
      - Triangulated face area (Eq. 5)
      - Face centre derivative w.r.t. point position (Eq. 8)
      - Face area derivative with chain rule through face centre (Eq. 6)
      - Pyramid volume for one face (Eq. 10)
      - Pyramid volume derivative

    IMPORTANT: These computations use a different face decomposition than
    OpenFOAM's built-in face::centre(). Do NOT mix them for gradient work.

\*---------------------------------------------------------------------------*/

#ifndef faceGeometry_H
#define faceGeometry_H

#include "face.H"
#include "pointField.H"
#include "vector.H"
#include "scalar.H"

namespace Foam
{

class faceGeometry
{
public:

    // Face centre as weighted sum of edge centres (Eq. 7)
    //   Cf = (1/2) * sum((Pi + Pi+1) * |Pi - Pi+1|) / sum(|Pi - Pi+1|)
    static point faceCentre
    (
        const UList<point>& points,
        const face& f
    );

    // Derivative of face centre w.r.t. point P (Eq. 8)
    // pointI is the MESH-GLOBAL point index.
    // Returns a 3x3 tensor: dCf/dP where each row is d(Cf_component)/dP
    static tensor dFaceCentre_dPoint
    (
        const UList<point>& points,
        const face& f,
        const label pointI
    );

    // Face area via triangulation from face centre (Eq. 5)
    //   Sf = (1/2) * sum(|(Pi - Cf) x (Pi+1 - Cf)|)
    static scalar faceArea
    (
        const UList<point>& points,
        const face& f,
        const point& Cf
    );

    // Total derivative of face area w.r.t. point P (Eq. 6)
    //   dSf/dP = partial_Sf/partial_P + (partial_Sf/partial_Cf) * dCf/dP
    // pointI is the MESH-GLOBAL point index.
    static vector dFaceArea_dPoint
    (
        const UList<point>& points,
        const face& f,
        const point& Cf,
        const tensor& dCf_dP,
        const label pointI
    );

    // Pyramid volume for one face with apex at cellCentre (Eq. 10)
    //   Vp = (1/6) * sum((Cf - Cc) . ((Pi - Cc) x (Pi+1 - Cc)))
    static scalar pyramidVolume
    (
        const UList<point>& points,
        const face& f,
        const point& Cf,
        const point& Cc
    );

    // Total derivative of pyramid volume w.r.t. point P
    // Includes chain rule through face centre contribution to Cf and Cc.
    // dCc_dP is the derivative of cell centre w.r.t. point P (tensor).
    static vector dPyramidVolume_dPoint
    (
        const UList<point>& points,
        const face& f,
        const point& Cf,
        const point& Cc,
        const tensor& dCf_dP,
        const tensor& dCc_dP,
        const label pointI
    );

    // Partial derivative of face area w.r.t. the face centre Cf only
    // (holding point positions fixed). Used as an intermediate for Eq. 6.
    static vector dFaceArea_dCf
    (
        const UList<point>& points,
        const face& f,
        const point& Cf
    );

    // Batch-compute face centres for all faces (avoids redundant recomputation)
    // Returns pointField of size nFaces
    static pointField computeAllFaceCentres
    (
        const UList<point>& points,
        const faceList& faces,
        const label nFaces
    );
};

}

#endif
