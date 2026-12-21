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
  Calculation of signed distance fields 
  (Google search AI) 
*******************************************************************************/

template <typename T> class MeshSDF {
public:
    // local tris
    struct Tri {
        uint32_t v[3];
    };

    // Precomputes face, edge, and angle-weighted vertex pseudonormals.
    // Assumes a closed(!), manifold, consistently oriented (CCW) triangle mesh.
    void build(TTriangles<T>& tris, T tolerance) {

        std::vector<std::pair<LINT,LINT>> badedges;
        assert(tris.manifold(tolerance,badedges));

        verts_ = tris.coords;
        for (LINT i = 0; i < tris.numFaces(); i++)
        {
          auto corners = tris.threeCornerNumbers(i);
          tris_.push_back({uint32_t(corners[0]),uint32_t(corners[1]),uint32_t(corners[2])});
        }

        const size_t num_v = verts_.size();
        const size_t num_t = tris_.size();

        face_normals_.resize(num_t);
        vertex_normals_.assign(num_v, {0.0, 0.0, 0.0});
        edge_normals_.resize(num_t);

        // Map undirected edge (min_v, max_v) -> sum of adjacent unit face normals
        std::unordered_map<uint64_t, TPoint<T>> edge_normal_sum;
        edge_normal_sum.reserve(num_t * 2);

        for (size_t t = 0; t < num_t; ++t) {
            const uint32_t i0 = tris_[t].v[0];
            const uint32_t i1 = tris_[t].v[1];
            const uint32_t i2 = tris_[t].v[2];

            const TPoint<T>& p0 = verts_[i0];
            const TPoint<T>& p1 = verts_[i1];
            const TPoint<T>& p2 = verts_[i2];

            const TPoint<T> e0 = +(p1 - p0);
            const TPoint<T> e1 = +(p2 - p1);
            const TPoint<T> e2 = +(p0 - p2);

            const TPoint<T> fn = +((p1 - p0) ^ (p2 - p0));
            face_normals_[t] = fn;

            // Corner interior angles for angle-weighted vertex pseudonormals
            const T a0 = std::acos(tcad::clamp(e0 * (e2 * -1.0), -1.0, 1.0));
            const T a1 = std::acos(tcad::clamp(e1 * (e0 * -1.0), -1.0, 1.0));
            const T a2 = std::acos(tcad::clamp(e2 * (e1 * -1.0), -1.0, 1.0));

            vertex_normals_[i0] = vertex_normals_[i0] + fn * a0;
            vertex_normals_[i1] = vertex_normals_[i1] + fn * a1;
            vertex_normals_[i2] = vertex_normals_[i2] + fn * a2;

            // Accumulate face normals onto the 3 undirected edges
            const uint64_t k0 = edgeKey(i0, i1);
            const uint64_t k1 = edgeKey(i1, i2);
            const uint64_t k2 = edgeKey(i2, i0);

            edge_normal_sum[k0] = edge_normal_sum[k0] + fn;
            edge_normal_sum[k1] = edge_normal_sum[k1] + fn;
            edge_normal_sum[k2] = edge_normal_sum[k2] + fn;
        }

        for (size_t v = 0; v < num_v; ++v) {
            vertex_normals_[v] = +vertex_normals_[v];
        }

        for (size_t t = 0; t < num_t; ++t) {
            const uint32_t i0 = tris_[t].v[0];
            const uint32_t i1 = tris_[t].v[1];
            const uint32_t i2 = tris_[t].v[2];

            edge_normals_[t][0] = +edge_normal_sum[edgeKey(i0, i1)]; // edge v0-v1
            edge_normals_[t][1] = +edge_normal_sum[edgeKey(i1, i2)]; // edge v1-v2
            edge_normals_[t][2] = +edge_normal_sum[edgeKey(i2, i0)]; // edge v2-v0
        }
    }

    // Evaluates exact signed distance from query point x to a candidate subset of triangles
    // (pass the triangle indices collected from the octree leaf + 1-cell halo).
    // Returns negative inside, positive outside.
    T signedDistance(const TPoint<T>& x, const std::vector<uint32_t>& candidate_tris) const {
        T best_dist_sq = std::numeric_limits<T>::max();
        TPoint<T> best_closest{};
        TPoint<T> best_pseudo{};

        for (uint32_t t : candidate_tris) {
            const uint32_t i0 = tris_[t].v[0];
            const uint32_t i1 = tris_[t].v[1];
            const uint32_t i2 = tris_[t].v[2];

            int feature_type = 0; // 0 = face, 1 = edge, 2 = vertex
            int feature_idx = 0;  // 0..2 for edge or vertex index
            const TPoint<T> cp = closestPointOnTriangle(
                x, verts_[i0], verts_[i1], verts_[i2], feature_type, feature_idx
            );

            const T d2 = (x - cp) * (x - cp);
            if (d2 < best_dist_sq) {
                best_dist_sq = d2;
                best_closest = cp;

                if (feature_type == 0) {
                    best_pseudo = face_normals_[t];
                } else if (feature_type == 1) {
                    best_pseudo = edge_normals_[t][feature_idx];
                } else {
                    best_pseudo = vertex_normals_[tris_[t].v[feature_idx]];
                }
            }
        }

        const T dist = std::sqrt(best_dist_sq);
        const T sign = (best_pseudo * (x - best_closest) >= 0.0) ? 1.0 : -1.0;
        return sign * dist;
    }

private:
    std::vector<TPoint<T>> verts_;
    std::vector<Tri> tris_;
    std::vector<TPoint<T>> face_normals_;
    std::vector<TPoint<T>> vertex_normals_;
    std::vector<std::array<TPoint<T>, 3>> edge_normals_;

    static uint64_t edgeKey(uint32_t a, uint32_t b) {
        if (a > b) std::swap(a, b);
        return (static_cast<uint64_t>(a) << 32) | static_cast<uint64_t>(b);
    }

};
