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
    Mesh quality reporting for the sphericity optimizer.

    Reports sphericity statistics (min/max/mean) and volume statistics
    (min/max, negative volume count). Supports both current mesh points
    and scratch pointField evaluation.

\*---------------------------------------------------------------------------*/

#ifndef meshQualityReporter_H
#define meshQualityReporter_H

#include "polyMesh.H"
#include "sphericityObjective.H"

namespace Foam
{

class meshQualityReporter
{
    const polyMesh& mesh_;
    sphericityObjective objective_;

public:

    explicit meshQualityReporter(const polyMesh& mesh);

    // Report sphericity statistics to Info stream
    void reportSphericity() const;
    void reportSphericity(const pointField& points) const;

    // Report volume statistics to Info stream
    void reportVolumes() const;
    void reportVolumes(const pointField& points) const;

    // Accessors for test verification
    scalar minSphericity() const;
    scalar maxSphericity() const;
    scalar minSphericity(const pointField& points) const;
    scalar maxSphericity(const pointField& points) const;

    scalar minVolume() const;
    scalar minVolume(const pointField& points) const;
    label negativeVolumeCount() const;
    label negativeVolumeCount(const pointField& points) const;
};

}

#endif
