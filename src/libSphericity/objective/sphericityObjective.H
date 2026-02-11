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
    Sphericity objective function for mesh optimization.

    Implements:
      - Per-cell sphericity (Eq. 1): Sph = (6V/pi)^(1/3) / (S/pi)^(1/2)
      - Sphericity derivative w.r.t. point position (Eq. 3)
      - Per-point gradient as average of cell contributions (Eq. 2)

\*---------------------------------------------------------------------------*/

#ifndef sphericityObjective_H
#define sphericityObjective_H

#include "polyMesh.H"

namespace Foam
{

class sphericityObjective
{
    const polyMesh& mesh_;

    // Pre-computed constants for sphericity formula
    static const scalar coeff_;  // 6^(1/3) * pi^(1/6)

    // Private cached helpers (used by bulk methods)
    scalar cellSphericity_
    (
        const label cellI,
        const UList<point>& points,
        const pointField& faceCentres
    ) const;

    vector dSphericity_dPoint_
    (
        const label cellI,
        const label pointI,
        const UList<point>& points,
        const pointField& faceCentres
    ) const;

    // Derivative using pre-computed V, S (avoids redundant V/S recomputation)
    vector dSphericity_dPoint_
    (
        const label cellI,
        const label pointI,
        const UList<point>& points,
        const pointField& faceCentres,
        scalar V,
        scalar S
    ) const;

public:

    explicit sphericityObjective(const polyMesh& mesh);

    // Per-cell sphericity value (Eq. 1)
    scalar cellSphericity(const label cellI) const;

    // Sphericity using provided points (for line search on scratch pointField)
    scalar cellSphericity
    (
        const label cellI,
        const UList<point>& points
    ) const;

    // Mean sphericity over all cells
    scalar meanSphericity() const;

    // Mean sphericity using provided points
    scalar meanSphericity(const UList<point>& points) const;

    // Derivative of sphericity for cellI w.r.t. point P (Eq. 3)
    vector dSphericity_dPoint
    (
        const label cellI,
        const label pointI
    ) const;

    // Derivative using provided points
    vector dSphericity_dPoint
    (
        const label cellI,
        const label pointI,
        const UList<point>& points
    ) const;

    // Sphericity using pre-computed face centres (for batch callers)
    scalar cellSphericity
    (
        const label cellI,
        const UList<point>& points,
        const pointField& faceCentres
    ) const;

    // Full gradient: per-point gradient averaged over surrounding cells (Eq. 2)
    // Returns vectorField of size nPoints
    vectorField gradient() const;

    // Gradient using provided points
    vectorField gradient(const UList<point>& points) const;
};

}

#endif
