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
#include <unordered_map>
#include <cmath>
#include <algorithm>
#include <limits>
#include <cstdint>

#include "tpoint.h"
#include "tmisc.h"
#include "TTriangles.h"

/*******************************************************************************
  Here is a fast, zero-dependency C++ implementation of Möller–Trumbore 
  edge-triangle intersection tailored specifically for extracting exact Hermite 
  points and face normals on sign-changing octree edges.
*******************************************************************************/

template <typename T> class EdgeHermiteExtractor {
public:

    template <typename T> struct HermiteSample {
        TPoint<T> point;    // Exact intersection point on the surface
        TPoint<T> normal;   // Raw unaveraged unit face normal of the intersected triangle
        bool exact;         // True if Möller-Trumbore hit a triangle, false if fallback was used
    };

    // Segment-triangle intersection (Möller-Trumbore) for segment p0 -> p1 (t in [0, 1]).
    // Double-sided (no backface culling) so both + -> - and - -> + transitions hit cleanly.
    static bool intersectSegmentTriangle(
        const TPoint<T>& p0, const TPoint<T>& p1,
        const TPoint<T>& v0, const TPoint<T>& v1, const TPoint<T>& v2,
        T& out_t, TPoint<T>& out_normal)
    {
        constexpr T kEps = 1e-12;
        constexpr T kBaryTol = 1e-9; // Slight tolerance to catch hits on shared triangle edges

        const TPoint<T> dir = p1 - p0;
        const TPoint<T> e1 = v1 - v0;
        const TPoint<T> e2 = v2 - v0;

        const TPoint<T> pvec = dir ^ e2;
        const T det = e1 * pvec;

        // Parallel to triangle plane
        if (std::abs(det) < kEps) {
            return false;
        }

        const T inv_det = 1.0 / det;
        const TPoint<T> tvec = p0 - v0;
        const T u = (tvec * pvec) * inv_det;
        if (u < -kBaryTol || u > 1.0 + kBaryTol) {
            return false;
        }

        const TPoint<T> qvec = tvec ^ e1;
        const T v = (dir * qvec) * inv_det;
        if (v < -kBaryTol || (u + v) > 1.0 + kBaryTol) {
            return false;
        }

        const T t = (e2 * qvec) * inv_det;
        if (t < -kBaryTol || t > 1.0 + kBaryTol) {
            return false;
        }

        out_t = tcad::clamp(t, 0.0, 1.0);
        out_normal = +(e1 ^ e2);
        return true;
    }

    // Extracts exact Hermite data (point + unit face normal) on a sign-changing octree edge [p0, p1].
    // s0, s1: SDF values at p0 and p1 (must have opposite signs).
    // candidate_tris: triangle indices from the octree cells sharing this edge.
    static HermiteSample<T> extractOnEdge(
        const TPoint<T>& p0, const TPoint<T>& p1,
        T s0, T s1,
        TTriangles<T>& tris,
        const std::vector<uint32_t>& candidate_tris)
    {
        // Linear SDF zero-crossing estimate used as tie-breaker if multiple triangles cross the edge
        const T denom = s0 - s1;
        const T t_est = (std::abs(denom) > 1e-18) ? tcad::clamp(s0 / denom, 0.0, 1.0) : 0.5;

        bool found = false;
        T best_t_diff = 1e9;
        T best_t = t_est;
        TPoint<T> best_normal{};

        for (uint32_t tri_idx : candidate_tris) {
            std::array<TPoint<T>,3> corners = tris.threeCorners(tri_idx);
            T t_hit = 0.0;
            TPoint<T> n_hit{};

            if (intersectSegmentTriangle(p0, p1,
              corners[0],corners[1],corners[2],t_hit, n_hit))
            {
                const T diff = std::abs(t_hit - t_est);
                if (!found || diff < best_t_diff) {
                    found = true;
                    best_t_diff = diff;
                    best_t = t_hit;
                    best_normal = n_hit;
                }
            }
        }

        if (found) {
            return {p0 + (p1 - p0) * best_t, best_normal, true};
        }

        // Fallback if numerical precision missed a grazing/vertex contact:
        // Use linear SDF interpolation point + normal of the first candidate triangle (if any)
        TPoint<T> fallback_n{0.0, 1.0, 0.0};
        if (!candidate_tris.empty()) {
            fallback_n = tris.faceNormal(candidate_tris[0]);
        }
        return {p0 + (p1 - p0) * t_est, fallback_n, false};
    }
};
