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
    Constraint manager for the sphericity mesh optimizer.

    Classifies each mesh point into one of six constraint types and provides
    methods to project gradients/directions and snap points back to constraint
    surfaces after optimization steps.

    Point classification (most restrictive wins):
      INTERIOR       - free to move in all directions
      BOUNDARY_SLIDE - tangent-plane projection + surface snap-back
      FEATURE_EDGE   - slide along feature edge direction only
      FEATURE_POINT  - frozen (>2 feature edges meet)
      FIXED          - user-specified frozen (per-patch config)
      LAYER_CELL     - interior point near layer cells, wall-normal frozen

    Feature edges are boundary edges where the angle between adjacent
    face normals exceeds a threshold (featureAngle from dictionary).

    Surface projection uses triSurfaceSearch (octree nearest-point) per
    patch for accurate snap-back on curved surfaces.

\*---------------------------------------------------------------------------*/

#ifndef constraintManager_H
#define constraintManager_H

#include "polyMesh.H"
#include "PtrList.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"

namespace Foam
{

class constraintManager
{
public:

    enum constraintType
    {
        INTERIOR = 0,
        BOUNDARY_SLIDE = 1,
        FEATURE_EDGE = 2,
        FEATURE_POINT = 3,
        FIXED = 4,
        LAYER_CELL = 5
    };


private:

    // Private data

        const polyMesh& mesh_;
        scalar featureAngleCos_;

        // Per-point data (size = nPoints)
        labelList pointType_;
        vectorField surfaceNormal_;   // unit outward normal (BOUNDARY_SLIDE)
        vectorField edgeDirection_;   // unit edge tangent (FEATURE_EDGE)
        vectorField layerNormal_;    // unit wall-normal (LAYER_CELL)
        pointField originalPoints_;   // snapshot at construction

        // Surface search per slide-patch
        PtrList<triSurface> patchSurfaces_;
        PtrList<triSurfaceSearch> patchSearches_;

        // Maps mesh point to surface search index (-1 if none)
        labelList pointSearchIndex_;


    // Private member functions

        // Classify all points based on dictionary and mesh topology
        void classifyPoints(const dictionary& dict);

        // Detect layer cells and classify INTERIOR points as LAYER_CELL
        void detectLayerCells(const dictionary& dict);

        // Build triSurface + triSurfaceSearch for each slide patch
        void buildSurfaceSearches();

        // Project a single vector for the given point type
        void projectVector(vector& v, const label ptI) const;


public:

    // Constructors

        constraintManager(const polyMesh& mesh, const dictionary& dict);


    // Destructor

        ~constraintManager();


    // Member Functions

        // Project gradient to feasible space (in-place)
        void projectGradient(vectorField& g) const;

        // Project search direction to feasible space (in-place)
        void projectDirection(vectorField& d) const;

        // Snap points back to constraint surfaces after step
        void projectPoints(pointField& points) const;

        // Access

            constraintType type(const label ptI) const
            {
                return static_cast<constraintType>(pointType_[ptI]);
            }

            const vector& surfaceNormal(const label ptI) const
            {
                return surfaceNormal_[ptI];
            }

            const vector& edgeDirection(const label ptI) const
            {
                return edgeDirection_[ptI];
            }

            const vector& layerNormal(const label ptI) const
            {
                return layerNormal_[ptI];
            }

            const pointField& originalPoints() const
            {
                return originalPoints_;
            }

        // Bool mask: true for LAYER_CELL points (for compositeObjective)
        boolList layerPointMask() const;

        // Count points of given type
        label countType(constraintType t) const;

        // Report classification summary to Info
        void report() const;
};

}

#endif
