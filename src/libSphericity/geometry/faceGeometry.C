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

#include "faceGeometry.H"

namespace Foam
{

// * * * * * * * * * * * * Static Member Functions * * * * * * * * * * * * * //

point faceGeometry::faceCentre
(
    const UList<point>& points,
    const face& f
)
{
    // Eq. 7: Cf = (1/2) * sum((Pi + Pi+1) * |Pi - Pi+1|) / sum(|Pi - Pi+1|)
    const label nPts = f.size();

    vector weightedSum(Zero);
    scalar totalWeight(0);

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const point& Pi = points[f[i]];
        const point& Pj = points[f[j]];

        const vector edge = Pi - Pj;
        const scalar edgeLen = max(mag(edge), SMALL);

        weightedSum += (Pi + Pj) * edgeLen;
        totalWeight += edgeLen;
    }

    return 0.5 * weightedSum / max(totalWeight, SMALL);
}


tensor faceGeometry::dFaceCentre_dPoint
(
    const UList<point>& points,
    const face& f,
    const label pointI
)
{
    // Eq. 8: quotient-rule differentiation of Eq. 7
    //
    // Cf = (1/2) * N / D  where
    //   N = sum((Pi + Pi+1) * |Pi - Pi+1|)    (vector)
    //   D = sum(|Pi - Pi+1|)                  (scalar)
    //
    // dCf/dP = (1/2) * (dN/dP * D - N outer (dD/dP)) / D^2
    //
    // Point P appears in edges (P_prev, P) and (P, P_next).
    // dN/dP and dD/dP only have contributions from those two edges.

    const label nPts = f.size();

    // Find local index of pointI in the face
    label localIdx = -1;
    for (label i = 0; i < nPts; ++i)
    {
        if (f[i] == pointI)
        {
            localIdx = i;
            break;
        }
    }

    // If point is not in this face, derivative is zero
    if (localIdx == -1)
    {
        return tensor(Zero);
    }

    // Compute N and D
    vector N(Zero);
    scalar D(0);

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const point& Pi = points[f[i]];
        const point& Pj = points[f[j]];

        const vector edge = Pi - Pj;
        const scalar edgeLen = max(mag(edge), SMALL);

        N += (Pi + Pj) * edgeLen;
        D += edgeLen;
    }

    // Compute dN/dP and dD/dP
    // P appears in two edges:
    //   edge_a: (P_prev, P)  where i = prev, j = localIdx
    //   edge_b: (P, P_next)  where i = localIdx, j = next

    const label prevIdx = (localIdx - 1 + nPts) % nPts;
    const label nextIdx = (localIdx + 1) % nPts;

    const point& P = points[f[localIdx]];
    const point& Pprev = points[f[prevIdx]];
    const point& Pnext = points[f[nextIdx]];

    // Edge a: Pprev -> P
    const vector edgeA = Pprev - P;
    const scalar lenA = max(mag(edgeA), SMALL);
    const vector edgeA_hat = edgeA / lenA;  // unit direction

    // Edge b: P -> Pnext
    const vector edgeB = P - Pnext;
    const scalar lenB = max(mag(edgeB), SMALL);
    const vector edgeB_hat = edgeB / lenB;

    // For edge_a = (Pprev, P):
    //   term_a = (Pprev + P) * |Pprev - P|
    //   d(term_a)/dP = I * lenA + (Pprev + P) outer (d|Pprev-P|/dP)
    //   where d|Pprev-P|/dP = -edgeA_hat  (since edgeA = Pprev - P)
    //
    // For edge_b = (P, Pnext):
    //   term_b = (P + Pnext) * |P - Pnext|
    //   d(term_b)/dP = I * lenB + (P + Pnext) outer (d|P-Pnext|/dP)
    //   where d|P-Pnext|/dP = edgeB_hat

    // dN/dP is a tensor (3x3): row r = d(N_r)/dP
    // dN/dP = I*lenA + (Pprev+P) outer (-edgeA_hat)
    //       + I*lenB + (P+Pnext) outer (edgeB_hat)
    tensor dN_dP =
        (lenA + lenB) * tensor::I
      + (Pprev + P) * (-edgeA_hat)   // outer product: vector * vector
      + (P + Pnext) * edgeB_hat;

    // dD/dP = d|Pprev-P|/dP + d|P-Pnext|/dP = -edgeA_hat + edgeB_hat
    vector dD_dP = -edgeA_hat + edgeB_hat;

    // dCf/dP = (1/2) * (dN_dP * D - N outer dD_dP) / D^2
    tensor result = 0.5 * (dN_dP * D - N * dD_dP) / (D * D);

    return result;
}


scalar faceGeometry::faceArea
(
    const UList<point>& points,
    const face& f,
    const point& Cf
)
{
    // Eq. 5: Sf = (1/2) * sum(|(Pi - Cf) x (Pi+1 - Cf)|)
    const label nPts = f.size();
    scalar area(0);

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const vector v1 = points[f[i]] - Cf;
        const vector v2 = points[f[j]] - Cf;
        area += mag(v1 ^ v2);
    }

    return 0.5 * area;
}


vector faceGeometry::dFaceArea_dCf
(
    const UList<point>& points,
    const face& f,
    const point& Cf
)
{
    // Partial derivative of face area w.r.t. Cf (holding points fixed)
    //
    // Sf = (1/2) * sum(|cross_i|)  where cross_i = (Pi - Cf) x (Pi+1 - Cf)
    //
    // d|cross_i|/dCf:
    //   Let c = v1 x v2, where v1 = Pi - Cf, v2 = Pi+1 - Cf
    //   d|c|/dCf = (c / |c|) . dc/dCf
    //   dc/dCf = d(v1 x v2)/dCf = (dv1/dCf) x v2 + v1 x (dv2/dCf)
    //          = (-I) x v2 + v1 x (-I)
    //   For component k:
    //     dc/d(Cf_k) = (-e_k) x v2 + v1 x (-e_k)
    //                = v2 x e_k + e_k x v1   (using anti-commutativity)
    //                = (v2 - v1) x e_k
    //                = (Pi+1 - Pi) x e_k

    const label nPts = f.size();
    vector dArea_dCf(Zero);

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const vector v1 = points[f[i]] - Cf;
        const vector v2 = points[f[j]] - Cf;
        const vector crossVec = v1 ^ v2;
        const scalar crossMag = max(mag(crossVec), SMALL);
        const vector crossHat = crossVec / crossMag;

        // d(v1 x v2)/d(Cf_k) = e_k x (v1 - v2) = e_k x (Pi - Pi+1)
        // d|c|/dCf has component k = crossHat . (e_k x (Pi - Pi+1))
        //                          = ((Pi - Pi+1) x crossHat)_k
        const vector negEdge = points[f[i]] - points[f[j]];
        dArea_dCf += negEdge ^ crossHat;
    }

    return 0.5 * dArea_dCf;
}


vector faceGeometry::dFaceArea_dPoint
(
    const UList<point>& points,
    const face& f,
    const point& Cf,
    const tensor& dCf_dP,
    const label pointI
)
{
    // Eq. 6: dSf/dP = partial_Sf/partial_P + (dSf/dCf) . dCf/dP
    //
    // where (dSf/dCf) . dCf/dP means: the vector (dSf/dCf) dotted with
    // the tensor dCf/dP to produce a vector.
    //
    // Actually dSf/dCf is a vector, dCf/dP is a tensor (3x3).
    // The chain rule gives: dSf/dP (vector) = partial_Sf/partial_P (vector)
    //   + dCf/dP^T . dSf/dCf (tensor^T dot vector = vector)

    const label nPts = f.size();

    // Find local index
    label localIdx = -1;
    for (label i = 0; i < nPts; ++i)
    {
        if (f[i] == pointI)
        {
            localIdx = i;
            break;
        }
    }

    // If point is not in this face, only the chain rule through Cf contributes
    vector partial_dSf_dP(Zero);

    if (localIdx != -1)
    {
        // Point P appears in triangles (P_prev, P, Cf_dummy) and (P, P_next, Cf_dummy)
        // Actually in the triangulation: triangle i uses (Pi, Pi+1, Cf)
        // P appears as Pi in triangle (localIdx) and as Pi+1 in triangle (prevIdx)
        //
        // Triangle i contribution to area: (1/2) * |cross_i|
        //   where cross_i = (Pi - Cf) x (Pi+1 - Cf)
        //
        // For triangle where P = Pi (i = localIdx):
        //   d|cross|/dP: v1 = P - Cf, v2 = Pnext - Cf
        //   d(v1 x v2)/dP_k = e_k x v2  (since dv1/dP_k = e_k, dv2/dP_k = 0)
        //   d|c|/dP_k = crossHat . (e_k x v2) = (v2 x crossHat)_k
        //   => d|c|/dP = v2 x crossHat

        const label prevIdx = (localIdx - 1 + nPts) % nPts;
        const label nextIdx = (localIdx + 1) % nPts;

        // Triangle localIdx: (P, Pnext) with centre Cf
        {
            const vector v1 = points[f[localIdx]] - Cf;
            const vector v2 = points[f[nextIdx]] - Cf;
            const vector crossVec = v1 ^ v2;
            const scalar crossMag = max(mag(crossVec), SMALL);
            const vector crossHat = crossVec / crossMag;

            partial_dSf_dP += v2 ^ crossHat;
        }

        // Triangle prevIdx: (Pprev, P) with centre Cf
        // Here P is Pi+1, so v2 = P - Cf
        // d(v1 x v2)/dP_k = v1 x e_k  (since dv2/dP_k = e_k)
        // d|c|/dP_k = crossHat . (v1 x e_k) = (e_k x crossHat ... )
        // Using a.(bxc) = b.(cxa): crossHat . (v1 x e_k) = v1 . (e_k x crossHat)
        //   = (e_k x crossHat) . v1 = ... but we need the vector form.
        // crossHat . (v1 x e_k): component k of what vector?
        // The vector whose k-th comp is crossHat . (v1 x e_k):
        //   = crossHat . (v1 x e_k) = e_k . (crossHat x v1)
        //   So the full vector is crossHat x v1
        {
            const vector v1 = points[f[prevIdx]] - Cf;
            const vector v2 = points[f[localIdx]] - Cf;
            const vector crossVec = v1 ^ v2;
            const scalar crossMag = max(mag(crossVec), SMALL);
            const vector crossHat = crossVec / crossMag;

            partial_dSf_dP += crossHat ^ v1;
        }

        partial_dSf_dP *= 0.5;
    }

    // Chain rule through face centre: dCf/dP^T . dSf/dCf
    const vector dSf_dCf = dFaceArea_dCf(points, f, Cf);

    // dCf/dP is stored as tensor where row i = d(Cf_i)/dP
    // We need dCf/dP^T . dSf_dCf:
    //   result_k = sum_j dCf_j/dP_k * dSf_dCf_j = (dCf/dP)^T . dSf_dCf
    const vector chainTerm = dCf_dP.T() & dSf_dCf;

    return partial_dSf_dP + chainTerm;
}


scalar faceGeometry::pyramidVolume
(
    const UList<point>& points,
    const face& f,
    const point& Cf,
    const point& Cc
)
{
    // Eq. 10: Vp = (1/6) * sum((Cf - Cc) . ((Pi - Cc) x (Pi+1 - Cc)))
    const label nPts = f.size();
    scalar vol(0);

    const vector d = Cf - Cc;

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const vector v1 = points[f[i]] - Cc;
        const vector v2 = points[f[j]] - Cc;
        vol += d & (v1 ^ v2);
    }

    return vol / 6.0;
}


vector faceGeometry::dPyramidVolume_dPoint
(
    const UList<point>& points,
    const face& f,
    const point& Cf,
    const point& Cc,
    const tensor& dCf_dP,
    const tensor& dCc_dP,
    const label pointI
)
{
    // Vp = (1/6) * sum_i (Cf - Cc) . ((Pi - Cc) x (Pi+1 - Cc))
    //
    // Let d = Cf - Cc, v1_i = Pi - Cc, v2_i = Pi+1 - Cc
    // Vp = (1/6) * sum_i d . (v1_i x v2_i)
    //
    // dVp/dP = (1/6) * sum_i [
    //   (dd/dP)^T . (v1_i x v2_i)
    //   + d . d(v1_i x v2_i)/dP
    // ]
    //
    // dd/dP = dCf/dP - dCc/dP  (tensor)
    //
    // d(v1_i x v2_i)/dP: only nonzero when P = Pi or P = Pi+1
    //   If P = Pi: dv1_i/dP = I - dCc/dP, dv2_i/dP = -dCc/dP
    //     d(v1 x v2)/dP_k = (e_k - dCc/dP_k_row) x v2 + v1 x (-dCc/dP_k_row)
    //     But for the direct P contribution (ignoring Cc dependency):
    //     partial(v1 x v2)/partial_P = [e_k x v2] per component

    const label nPts = f.size();

    const vector d = Cf - Cc;
    const tensor dd_dP = dCf_dP - dCc_dP;

    // Sum over all sub-triangles
    vector result(Zero);

    for (label i = 0; i < nPts; ++i)
    {
        const label j = (i + 1) % nPts;
        const vector v1 = points[f[i]] - Cc;
        const vector v2 = points[f[j]] - Cc;
        const vector crossVec = v1 ^ v2;

        // Term 1: (dd/dP)^T . cross
        result += dd_dP.T() & crossVec;

        // Term 2: d . d(v1 x v2)/dP per component
        // dv1/dP_k = delta(f[i]==P)*e_k - column_k(dCc_dP)

        for (label k = 0; k < 3; ++k)
        {
            // dv1/dP_k as a vector
            vector dv1_dPk(Zero);
            if (f[i] == pointI)
            {
                dv1_dPk[k] += 1.0;
            }
            dv1_dPk[0] -= dCc_dP.xx() * (k == 0) + dCc_dP.xy() * (k == 1) + dCc_dP.xz() * (k == 2);
            dv1_dPk[1] -= dCc_dP.yx() * (k == 0) + dCc_dP.yy() * (k == 1) + dCc_dP.yz() * (k == 2);
            dv1_dPk[2] -= dCc_dP.zx() * (k == 0) + dCc_dP.zy() * (k == 1) + dCc_dP.zz() * (k == 2);

            vector dv2_dPk(Zero);
            if (f[j] == pointI)
            {
                dv2_dPk[k] += 1.0;
            }
            dv2_dPk[0] -= dCc_dP.xx() * (k == 0) + dCc_dP.xy() * (k == 1) + dCc_dP.xz() * (k == 2);
            dv2_dPk[1] -= dCc_dP.yx() * (k == 0) + dCc_dP.yy() * (k == 1) + dCc_dP.yz() * (k == 2);
            dv2_dPk[2] -= dCc_dP.zx() * (k == 0) + dCc_dP.zy() * (k == 1) + dCc_dP.zz() * (k == 2);

            const vector dCross = (dv1_dPk ^ v2) + (v1 ^ dv2_dPk);
            result[k] += d & dCross;
        }
    }

    return result / 6.0;
}


pointField faceGeometry::computeAllFaceCentres
(
    const UList<point>& points,
    const faceList& faces,
    const label nFaces
)
{
    pointField centres(nFaces);

    for (label fI = 0; fI < nFaces; ++fI)
    {
        centres[fI] = faceCentre(points, faces[fI]);
    }

    return centres;
}

}
// ************************************************************************* //
