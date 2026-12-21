/*
BSD 2-Clause License

Copyright (c) 2026, Andrey Kudryavtsev (andrewkoudr@hotmail.com)
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

#pragma once

#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <unordered_map>

#include "tpoint.h"


/*******************************************************************************
  3D mesh by Delaunay and Google Search AI

The 4-Step Pipeline

1. Super-Tetrahedron Setup: Enclose all points from both surfaces inside one 
  massive tetrahedron.
2. Bowyer-Watson Insertion: Insert every surface vertex one by one. Find all 
  tetrahedra whose circumsphere contains the new point, delete them to form a 
  star-shaped cavity, and connect the new point to the boundary triangles of 
  that cavity.
3. Cleanup: Remove all tetrahedra connected to the initial super-tetrahedron 
  vertices.
4. Domain Filtering (Using Your Normals): Keep only tetrahedra that lie between 
  your two surfaces. Because your input triangles have inward-pointing normals, 
  you can check if a tetrahedron's centroid lies on the "inside" side of its 
  nearest boundary triangle, or use flood-filling bounded by your input 
  triangle faces.


Critical Caveats for Thin Boundary Layers

When meshing a thin gap between two curved surfaces, keep three practical 
  hurdles in mind:

• Curvature Bridging (Exterior Tets): Bowyer-Watson creates the convex hull 
  of your combined point sets. If your outer or inner surface is concave, 
  Delaunay will create unwanted tetrahedra bridging across the outside of the curve.
  How to filter them: For every generated tetrahedron, compute its centroid 

  C = (v0 + v1 + v2 + v3) / 4

  Find the closest input triangle (with centroid T and inward normal N). 
  If (C - T) * N < 0.0, delete it.

• Missing Input Triangles (Flips):
  Because your points are already refined, almost all input triangles will 
  appear automatically as faces of your tetrahedra. However, if two surfaces 
  are much farther apart than the surface triangle edge length (high aspect ratio), 
  a surface triangle might get "flipped" across the gap. You can verify this by 
  checking if every input Face exists in your final tets list.

• Co-planar/Co-spherical Points: If your surfaces are structured grids (e.g., 
  quads split into triangles), 5 points will frequently lie on the exact same 
  sphere. Add a tiny random jitter (10^-9 × edge_length) to vertex coordinates 
  during triangulation—and snap them back afterward—to prevent floating-point 
  ties from leaving holes in your cavity.

*******************************************************************************/

/** Face. */
struct Face {
  int v[3];
};

/** Face to count # faces. */
struct FaceEntry {
  Face original;
  int count = 0;
};

/** Branchless 3-element sorting network for canonical map keys. */
std::array<int, 3> makeFaceKey(int a, int b, int c) 
{
  std::array<int, 3> key = {a, b, c};
  if (key[0] > key[1]) std::swap(key[0], key[1]);
  if (key[1] > key[2]) std::swap(key[1], key[2]);
  if (key[0] > key[1]) std::swap(key[0], key[1]);
  return key;
}

/** Face hash. */
struct FaceHash 
{
  std::size_t operator()(const std::array<int, 3>& f) const noexcept 
  {
    std::size_t h = std::hash<int>{}(f[0]);
    h ^= std::hash<int>{}(f[1]) + 0x9e3779b9 + (h << 6) + (h >> 2);
    h ^= std::hash<int>{}(f[2]) + 0x9e3779b9 + (h << 6) + (h >> 2);
    return h;
  }
};

/** 1. Circumsphere Check: Returns true if point 'p' is inside circumsphere of (a,b,c,d)
  Note: Assumes (a,b,c,d) has positive orientation! */
template <typename T> bool inCircumsphere(const TPoint<T>& a, const TPoint<T>& b, const TPoint<T>& c, 
  const TPoint<T>& d, const TPoint<T>& p, T tolerance) 
{
  TPoint<T> ad = a - d, bd = b - d, cd = c - d, pd = p - d;
    
  // Ensure positive orientation via scalar triple product
  T orient = ad * (bd ^ cd);
  if (std::abs(orient) < tolerance) 
    return false; // Degenerate coplanar tet

  TPoint<T> ap = a - p, bp = b - p, cp = c - p;
  T ap2 = ap * ap, bp2 = bp * bp, cp2 = cp * cp;

  T det = ap.X * (bp.Y * cp2 - cp.Y * bp2) - ap.Y * (bp.X * cp2 - cp.X * bp2) + ap2 * (bp.X * cp.Y - cp.X * bp.Y)
    - (bp.X * (cp.Y * ap2 - ap.Y * cp2) - bp.Y * (cp.X * ap2 - ap.X * cp2) + bp2 * (cp.X * ap.Y - ap.X * cp.Y))
    + (cp.X * (ap.Y * bp2 - bp.Y * ap2) - cp.Y * (ap.X * bp2 - bp.X * ap2) + cp2 * (ap.X * bp.Y - bp.X * ap.Y));
    // Simplified: standard 4x4 relative determinant is preferred for production

  // Exact 4x4 relative determinant (a-p, b-p, c-p, d-p)
  T dp2 = pd * pd;
  T m[4][4] = {
    {ap.X, ap.Y, ap.Z, ap2},
    {bp.X, bp.Y, bp.Z, bp2},
    {cp.X, cp.Y, cp.Z, cp2},
    {-pd.X, -pd.Y, -pd.Z, dp2}
  };
    
  // Determinant calculation (expand along 4th column)
  auto det3 = [](T a0, T a1, T a2, T b0, T b1, T b2, T c0, T c1, T c2) {
    return a0*(b1*c2 - b2*c1) - a1*(b0*c2 - b2*c0) + a2*(b0*c1 - b1*c0);
  };

  T d4 = -m[0][3] * det3(m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2], m[3][0], m[3][1], m[3][2])
    +m[1][3] * det3(m[0][0], m[0][1], m[0][2], m[2][0], m[2][1], m[2][2], m[3][0], m[3][1], m[3][2])
    -m[2][3] * det3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[3][0], m[3][1], m[3][2])
    +m[3][3] * det3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]);

  return (orient > 0.0) ? (d4 > 0.0) : (d4 < 0.0);
}

template <typename T> struct BoundaryTri {
  int v[3];
  TPoint<T> normal; // Must point INSIDE the domain
};

/** Helper: Closest point on triangle (a, b, c) to point p. */
template <typename T> TPoint<T> closestPointOnTriangle(const TPoint<T>& p, const TPoint<T>& a, 
  const TPoint<T>& b, const TPoint<T>& c) 
{
  TPoint<T> ab = b - a, ac = c - a, ap = p - a;
  T d1 = ab * ap, d2 = ac * ap;
  if (d1 <= 0.0 && d2 <= 0.0) 
    return a; // Barycentric (1,0,0)

  TPoint<T> bp = p - b;
  T d3 = ab * bp, d4 = ac * bp;
  if (d3 >= 0.0 && d4 <= d3) 
    return b; // Barycentric (0,1,0)

  T vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) 
  {
    T v = d1 / (d1 - d3);
    return a + ab * v; // Barycentric (1-v,v,0)
  }

  TPoint<T> cp = p - c;
  T d5 = ab * cp, d6 = ac * cp;
  if (d6 >= 0.0 && d5 <= d6) 
    return c; // Barycentric (0,0,1)

  T vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    T w = d2 / (d2 - d6);
    return a + ac * w; // Barycentric (1-w,0,w)
  }

  T va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    T w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    return b + (c - b) * w; // Barycentric (0,1-w,w)
  }

  T denom = 1.0 / (va + vb + vc);
  T v = vb * denom;
  T w = vc * denom;
  return a + ab * v + ac * w; // Inside face region
}

//// Removes all exterior tetrahedra using inward-pointing boundary normals
//template <typename T> void filterExteriorTets(std::vector<Tet>& tets, 
//  const std::vector<TPoint<T>>& points, 
//  const std::vector<BoundaryTri<T>>& boundaryTris) 
//{
//  tets.erase(std::remove_if(tets.begin(), tets.end(), [&](const Tet& t) 
//  {
//    // 1. Compute tetrahedron centroid
//    TPoint<T> centroid = (points[t.v[0]] + points[t.v[1]] + points[t.v[2]] + points[t.v[3]]) * 0.25;
//
//    // 2. Find the closest point on the entire boundary surface
//    T minDistSq = std::numeric_limits<T>::max();
//    TPoint<T> bestClosestPt;
//    TPoint<T> bestNormal;
//
//    for (const auto& tri : boundaryTris) {
//      TPoint<T> cp = closestPointOnTriangle(centroid, points[tri.v[0]], points[tri.v[1]], points[tri.v[2]]);
//      TPoint<T> diff = centroid - cp;
//      T distSq = diff * diff;
//
//      if (distSq < minDistSq) {
//        minDistSq = distSq;
//        bestClosestPt = cp;
//        bestNormal = tri.normal;
//      }
//    }
//
//    // 3. Check if centroid is on the inward side of the closest surface point
//    TPoint<T> toCentroid = centroid - bestClosestPt;
//        
//    // If dot product <= 0, the tetrahedron lies outside the inward normal -> remove it
//    return (toCentroid * bestNormal) <= 0.0;
//  }), tets.end());
//}





template <typename T> struct Tri {
  int v[3];
  TPoint<T> normal; // Must point INTO the gap between the two surfaces
};
    
template <typename T> struct SurfaceMesh {
  std::vector<TPoint<T>> vertices;
  std::vector<Tri<T>> triangles;
};

/** Orientation determinant: > 0 if d is on positive side of (a,b,c). */
template <typename T> T orient3D(const TPoint<T>& a, const TPoint<T>& b, const TPoint<T>& c, const TPoint<T>& d) {
  return (a - d) * ((b - d) ^ (c - d));
}

/** Circumsphere test. */
template <typename T> bool inCircumsphere2(const TPoint<T>& a, const TPoint<T>& b, const TPoint<T>& c, const TPoint<T>& d, 
  const TPoint<T>& p) 
{
  T orient = orient3D(a, b, c, d);
  if (std::abs(orient) < 1e-14) //!!!!!!!
    return false;

  TPoint<T> ap = a - p, bp = b - p, cp = c - p, dp = d - p;
  T ap2 = ap * ap, bp2 = bp * bp, cp2 = cp * cp, dp2 = dp * dp;

  auto det3 = [](T a0, T a1, T a2, T b0, T b1, T b2, T c0, T c1, T c2) {
    return a0 * (b1 * c2 - b2 * c1) - a1 * (b0 * c2 - b2 * c0) + a2 * (b0 * c1 - b1 * c0);
  };

  T d4 = -ap2 * det3(bp.X, bp.Y, bp.Z, cp.X, cp.Y, cp.Z, dp.X, dp.Y, dp.Z)
    +bp2 * det3(ap.X, ap.Y, ap.Z, cp.X, cp.Y, cp.Z, dp.X, dp.Y, dp.Z)
    -cp2 * det3(ap.X, ap.Y, ap.Z, bp.X, bp.Y, bp.Z, dp.X, dp.Y, dp.Z)
    +dp2 * det3(ap.X, ap.Y, ap.Z, bp.X, bp.Y, bp.Z, cp.X, cp.Y, cp.Z);

  return (orient > 0) ? (d4 > 0) : (d4 < 0);
}







/** Tetrahedron with circumsphere. */
template <typename T> struct Tet 
{
  int v[4];
  TPoint<T> center;
  T radiusSq;
  T maxX; // center.x + radius (for sweep-line retirement)
  bool bad = false;
};

/** Helper: Create a Tet and precompute its sphere ONCE. */
template <typename T> Tet<T> makeTet(int v0, int v1, int v2, int v3, const std::vector<TPoint<T>>& pts) 
{
  Tet<T> t;
  t.v[0] = v0; t.v[1] = v1; t.v[2] = v2; t.v[3] = v3;

  TPoint<T> a = pts[v0], u = pts[v1] - a, v = pts[v2] - a, w = pts[v3] - a;
  TPoint<T> vXw = v ^ w, wXu = w ^ u, uXv = u ^ v;
  T denom = 2.0 * u * vXw;

  if (std::abs(denom) > 1e-15) //!!!!!!!
  {
    TPoint<T> r = (vXw * (u * u) + wXu * (v * v) + uXv * (w * w)) * (1.0 / denom);
    t.center = a + r;
    t.radiusSq = r * r;
    t.maxX = t.center.X + std::sqrt(t.radiusSq);
  } else 
  {
    t.radiusSq = -1.0; // Degenerate
    t.maxX = std::numeric_limits<T>::max();
  }
  return t;
}
























/** Main function: Fills the layer between surfA and surfB with valid tetrahedra. */
template <typename T> std::vector<Tet<T>> meshLayerBetweenSurfaces(
  const SurfaceMesh<T>& surfA,
  const SurfaceMesh<T>& surfB,
  T maxLayerThickness,      // e.g., 1.5 * expected gap thickness
  std::vector<TPoint<T>>& outPoints   // Combined vertex list returned to caller
) 
{
  outPoints.clear();
  std::vector<int> surfaceId; // 0 for surfA, 1 for surfB
  std::vector<Tri<T>> allTris;

  // 1. Merge vertices and triangles from both surfaces
  for (const auto& v : surfA.vertices) 
  {
    outPoints.push_back(v);
    surfaceId.push_back(0);
  }
  for (const auto& t : surfA.triangles) 
  {
    allTris.push_back(t);
  }

  int offsetB = static_cast<int>(surfA.vertices.size());
  for (const auto& v : surfB.vertices) 
  {
    outPoints.push_back(v);
    surfaceId.push_back(1);
  }
  for (const auto& t : surfB.triangles) 
  {
    allTris.push_back({{t.v[0] + offsetB, t.v[1] + offsetB, t.v[2] + offsetB}, t.normal});
  }

  int numInput = static_cast<int>(outPoints.size());

  // 2. Build dynamic bounding box for Super-Tetrahedron
  TPoint<T> minB = outPoints[0], maxB = outPoints[0];
  for (const auto& p : outPoints) {
    minB.X = std::min(minB.X, p.X); minB.Y = std::min(minB.Y, p.Y); minB.Z = std::min(minB.Z, p.Z);
    maxB.X = std::max(maxB.X, p.X); maxB.Y = std::max(maxB.Y, p.Y); maxB.Z = std::max(maxB.Z, p.Z);
  }
  TPoint<T> center = (minB + maxB) * 0.5;
  T span = std::max({maxB.X - minB.X, maxB.Y - minB.Y, maxB.Z - minB.Z}) * 10.0 + 1.0;

  outPoints.push_back(center + TPoint<T>{-span, -span, -span});
  outPoints.push_back(center + TPoint<T>{ 3 * span, -span, -span});
  outPoints.push_back(center + TPoint<T>{-span,  3 * span, -span});
  outPoints.push_back(center + TPoint<T>{-span, -span,  3 * span});

//!!!!!!!!  std::vector<Tet> tets;
//  tets.push_back({{numInput, numInput + 1, numInput + 2, numInput + 3}, false});





  //// 1. Sort input point indices by X coordinate (keeps active mesh slice tiny)
  //std::vector<int> order(numInput);
  //std::iota(order.begin(), order.end(), 0);
  //std::sort(order.begin(), order.end(), [&](int i, int j) {
  //  return outPoints[i].X < outPoints[j].X;
  //});

  std::vector<Tet<T>> activeTets;
  std::vector<Tet<T>> finishedTets; // Retired tets that can never be touched again
  activeTets.push_back(makeTet(numInput, numInput + 1, numInput + 2, numInput + 3, outPoints));

  // Declare outside the loop so heap memory is reused across iterations
  std::unordered_map<std::array<int, 3>, FaceEntry, FaceHash> cavityFaces;
  cavityFaces.reserve(64000); //!!!!!!!

  // 2. Insert points in sorted X order
  //for (int idx : order) 
  for (int idx = 0; idx < numInput; idx++) 
  {
    const TPoint<T>& p = outPoints[idx];
    cavityFaces.clear();

    // Fast loop: only checks activeTets, and retires any tet behind the X sweep-line
    size_t writeIdx = 0;
    for (size_t i = 0; i < activeTets.size(); ++i) 
    {
      Tet<T>& t = activeTets[i];

      //// Sweep-line check: if p.x > t.maxX, NO future point can ever enter t's sphere!
      //if (p.X > t.maxX) {
      //  finishedTets.push_back(t);
      //  continue; // Do not keep in activeTets
      //}

      // Ultra-fast cached sphere check (just 3 muls, 5 adds, 1 compare)
      TPoint<T> d = p - t.center;
      if ((d * d) < t.radiusSq) 
      {
        Face f[4] = {
          {{t.v[0], t.v[2], t.v[1]}},
          {{t.v[0], t.v[1], t.v[3]}},
          {{t.v[0], t.v[3], t.v[2]}},
          {{t.v[1], t.v[2], t.v[3]}}
        };
        for (int k = 0; k < 4; ++k) 
        {
          auto key = makeFaceKey(f[k].v[0], f[k].v[1], f[k].v[2]);
          auto& entry = cavityFaces[key];
          if (entry.count == 0) 
            entry.original = f[k];
          entry.count++;
        }
        continue; // Bad tet is dropped (not copied to writeIdx)
      }

      // Keep valid active tet in-place (avoids std::remove_if pass)
      activeTets[writeIdx++] = t;
    }
    activeTets.resize(writeIdx);

    // Re-triangulate cavity (precomputes sphere ONCE per new tet)
    for (const auto& entry : cavityFaces) 
    {
        if (entry.second.count == 1) 
        {
          activeTets.push_back(makeTet(entry.second.original.v[0], entry.second.original.v[1], 
            entry.second.original.v[2], idx, outPoints));
        }
    }
  }

  // Merge remaining activeTets into finishedTets at the end
  finishedTets.insert(finishedTets.end(), activeTets.begin(), activeTets.end());


//    tets.erase(std::remove_if(tets.begin(), tets.end(), [](const Tet& t) { return t.bad; }), tets.end());

  // Remove super-tetrahedron connections and restore outPoints size
  finishedTets.erase(std::remove_if(finishedTets.begin(), finishedTets.end(), [numInput](const Tet<T>& t) 
  {
    return t.v[0] >= numInput || t.v[1] >= numInput || t.v[2] >= numInput || t.v[3] >= numInput;
  }), finishedTets.end());
  outPoints.resize(numInput);

  // 4. Filter: Keep only valid interior layer tetrahedra
  T maxDistSq = (maxLayerThickness * 0.5) * (maxLayerThickness * 0.5);

  finishedTets.erase(std::remove_if(finishedTets.begin(), finishedTets.end(), [&](const Tet<T>& t) 
  {
    // No, surface 0 may have sharp edges, therefore all 4 nodes on surface 0
    //
    // Rule A: A single-layer bridging tet must touch BOTH surfaces
    // (i.e. 3 vertices on A + 1 on B, 2 on A + 2 on B, or 1 on A + 3 on B)
    int sumIds = surfaceId[t.v[0]] + surfaceId[t.v[1]] + surfaceId[t.v[2]] + surfaceId[t.v[3]];
 //   if (sumIds == 4) // surface 0 may have all nodes on surface 0
 //     return true;
    if (sumIds == 0 || sumIds == 4) return true; // All 4 vertices on the same surface -> exterior bridge

    // Rule B: Centroid must lie on the inward-normal side of the closest surface triangle
    TPoint<T> centroid = (outPoints[t.v[0]] + outPoints[t.v[1]] + outPoints[t.v[2]] + outPoints[t.v[3]]) * 0.25;
    T minDistSq = std::numeric_limits<T>::max();
    TPoint<T> bestClosestPt, bestNormal;

    for (const auto& tri : allTris) 
    {
      TPoint<T> cp = closestPointOnTriangle(centroid, outPoints[tri.v[0]], outPoints[tri.v[1]], outPoints[tri.v[2]]);
      TPoint<T> diff = centroid - cp;
      T dSq = diff * diff;
      if (dSq < minDistSq) {
        minDistSq = dSq;
        bestClosestPt = cp;
        bestNormal = tri.normal;
      }
    }

    // Remove if outside inward normal OR further than half the max gap thickness (overhanging fringe)
    if (minDistSq > maxDistSq) 
      return true;
    if ((centroid - bestClosestPt) * bestNormal <= 0.0) 
      return true;

    return false;
  }), finishedTets.end());

  // 5. Enforce positive Jacobian / volume on all remaining tetrahedra
  for (auto& t : finishedTets) 
  {
    if (orient3D(outPoints[t.v[0]], outPoints[t.v[1]], outPoints[t.v[2]], outPoints[t.v[3]]) < 0.0) 
    {
      std::swap(t.v[0], t.v[1]);
    }
  }

  return finishedTets;
}

/*
// Closest point on triangle (a,b,c) to point p
TPoint<T> closestPointOnTriangle(const TPoint<T>& p, const TPoint<T>& a, const TPoint<T>& b, const TPoint<T>& c) 
{
  TPoint<T> ab = b - a, ac = c - a, ap = p - a;
  T d1 = ab.dot(ap), d2 = ac.dot(ap);
  if (d1 <= 0.0 && d2 <= 0.0) return a;

  TPoint<T> bp = p - b;
  T d3 = ab.dot(bp), d4 = ac.dot(bp);
  if (d3 >= 0.0 && d4 <= d3) return b;

  T vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) return a + ab * (d1 / (d1 - d3));

  TPoint<T> cp = p - c;
  T d5 = ab.dot(cp), d6 = ac.dot(cp);
  if (d6 >= 0.0 && d5 <= d6) return c;

  T vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) return a + ac * (d2 / (d2 - d6));

  T va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
      return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
  }

  T denom = 1.0 / (va + vb + vc);
  return a + ab * (vb * denom) + ac * (vc * denom);
}
*/