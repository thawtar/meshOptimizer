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
    Composite objective combining sphericity and volume deviation (Eq. 16-17).

    For non-layer points, the gradient is pure sphericity (Eq. 2).
    For layer points, the gradient uses the composite formula:

        dF_obj/dP = dSph/dP * (1 - V_dev) - avgSph * dV_dev/dP    (Eq. 17)

    This prevents layer cells from shrinking during optimization while
    still improving their tangential quality.

    The scalar objective (meanSphericity) always delegates to
    sphericityObjective — the volume deviation acts as a gradient
    regularizer, not a separate scalar objective for line search.

\*---------------------------------------------------------------------------*/

#ifndef compositeObjective_H
#define compositeObjective_H

#include "polyMesh.H"
#include "sphericityObjective.H"
#include "volumeDeviationObjective.H"

namespace Foam
{

class compositeObjective
{
    const polyMesh& mesh_;
    sphericityObjective sphObj_;
    volumeDeviationObjective vdevObj_;
    boolList isLayerPoint_;
    bool hasLayers_;

public:

    // No layer points — pure sphericity behaviour
    explicit compositeObjective(const polyMesh& mesh);

    // With layer point mask
    compositeObjective(const polyMesh& mesh, const boolList& isLayerPoint);


    // Mean sphericity (delegates to sphericityObjective, for line search)
    scalar meanSphericity() const;
    scalar meanSphericity(const UList<point>& points) const;

    // Blended gradient: Eq. 2 for non-layer, Eq. 17 for layer points
    vectorField gradient() const;
    vectorField gradient(const UList<point>& points) const;

    // Access
    const sphericityObjective& sphericity() const { return sphObj_; }
    const volumeDeviationObjective& volumeDeviation() const
    {
        return vdevObj_;
    }
    bool hasLayerPoints() const { return hasLayers_; }
};

}

#endif
