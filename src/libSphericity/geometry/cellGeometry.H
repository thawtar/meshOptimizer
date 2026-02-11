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
    Cell-level geometric computations for the sphericity mesh optimizer.

    Implements:
      - Cell centre from face centres
      - Cell surface area as sum of face areas (Eq. 4)
      - Cell volume as sum of pyramid volumes (Eq. 9)
      - Derivatives of all quantities w.r.t. point position

\*---------------------------------------------------------------------------*/

#ifndef cellGeometry_H
#define cellGeometry_H

#include "polyMesh.H"
#include "faceGeometry.H"

namespace Foam
{

class cellGeometry
{
public:

    // Cell centre as average of weighted face centres (Eq. 7 applied per face)
    static point cellCentre
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces
    );

    // Cell centre using pre-computed face centres (avoids redundant faceCentre calls)
    static point cellCentre
    (
        const cell& c,
        const pointField& faceCentres
    );

    // Derivative of cell centre w.r.t. point P (tensor: row r = d(Cc_r)/dP)
    static tensor dCellCentre_dPoint
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const label pointI
    );

    // Cell surface area = sum of face areas (Eq. 4)
    static scalar cellSurface
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces
    );

    // Cell surface area using pre-computed face centres
    static scalar cellSurface
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const pointField& faceCentres
    );

    // Derivative of cell surface w.r.t. point P
    static vector dCellSurface_dPoint
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const label pointI
    );

    // Derivative of cell surface using pre-computed face centres
    static vector dCellSurface_dPoint
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const label pointI,
        const pointField& faceCentres
    );

    // Cell volume = sum of pyramid volumes (Eq. 9)
    // faceOwner and cellI are needed to determine face orientation:
    // faces are stored CCW from owner side; for neighbour cells,
    // the pyramid volume sign must be flipped.
    static scalar cellVolume
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const labelList& faceOwner,
        const label cellI
    );

    // Cell volume using pre-computed face centres
    static scalar cellVolume
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const labelList& faceOwner,
        const label cellI,
        const pointField& faceCentres
    );

    // Derivative of cell volume w.r.t. point P
    static vector dCellVolume_dPoint
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const labelList& faceOwner,
        const label cellI,
        const label pointI
    );

    // Derivative of cell volume using pre-computed face centres
    static vector dCellVolume_dPoint
    (
        const UList<point>& points,
        const cell& c,
        const faceList& faces,
        const labelList& faceOwner,
        const label cellI,
        const label pointI,
        const pointField& faceCentres
    );

    // Batch-compute cell volumes for all cells (avoids redundant recomputation)
    // Returns scalarField of size nCells
    static scalarField computeAllCellVolumes
    (
        const UList<point>& points,
        const cellList& cells,
        const faceList& faces,
        const labelList& faceOwner,
        const label nCells,
        const pointField& faceCentres
    );

    // Batch-compute cell surface areas for all cells
    // Returns scalarField of size nCells
    static scalarField computeAllCellSurfaces
    (
        const UList<point>& points,
        const cellList& cells,
        const faceList& faces,
        const label nCells,
        const pointField& faceCentres
    );
};

}

#endif
