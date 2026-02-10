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
    Volume deviation objective for layer cell handling (Eq. 14-15).

    Measures how uniformly-sized the cells around a mesh point are.
    Used as a regularizer in the composite objective to prevent layer
    cell shrinkage during sphericity optimization.

    V_dev(P) = (1/M) * sum( ((Vi - Vbar) / Vbar)^2 )

    The gradient includes the full derivative (correcting the paper's
    assumption that Vbar is independent of P).

\*---------------------------------------------------------------------------*/

#ifndef volumeDeviationObjective_H
#define volumeDeviationObjective_H

#include "polyMesh.H"

namespace Foam
{

class volumeDeviationObjective
{
    const polyMesh& mesh_;

public:

    explicit volumeDeviationObjective(const polyMesh& mesh);

    // Per-point volume deviation (Eq. 14)
    scalar volumeDeviation(label ptI) const;
    scalar volumeDeviation(label ptI, const UList<point>& points) const;

    // Per-point gradient of volume deviation
    // Full derivative including dVbar/dP correction term
    vector dVolumeDeviation_dPoint(label ptI) const;
    vector dVolumeDeviation_dPoint
    (
        label ptI,
        const UList<point>& points
    ) const;

    // Batch parallel functions: compute all points at once with single sync
    // Returns scalarField/vectorField of size nPoints
    scalarField allVolumeDeviations(const UList<point>& points) const;
    vectorField allDVolumeDeviation_dPoint(const UList<point>& points) const;
};

}

#endif
