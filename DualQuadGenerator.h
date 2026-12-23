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
#include "OOctree.h"

/*******************************************************************************
  Dual quad generator
  (Google search AI) 
*******************************************************************************/

/**
                        OLD
                        ===

                           7-----------------6 
                          /|                /|    
                         / |               / |     
                        /  |              /  |          
                       4-----------------5   |   
       Z               |   |             |   |     
                       |   |             |   |    
       |    Y          |   |             |   |
       |               |   3-----------------2 
       |  /            |  /              |  / 
       | /             | /               | / 
       |/              |/                |/
       *------ X       0-----------------1

                        NEW (corner_sdf[12], kEdges[12][3])
                        ===================================
                            B0110             
                           6-------(3)-------7 B0111
                          /|                /|    
                        (6)|              (7)|     
                        / B0100           /  |        
                       4-------(2)-------5 B0101      
       Z               |  (10)           |  (11)     
                       |   |             |   |    
       |    Y          |   |B0010        (9) |
       |              (8)  2-------(1)---|---3 B0011
       |  /            |  /              |  / 
       | /             | (4)             | (5) 
       |/              |/                |/
       *------ X       0-------(0)-------1
                       B0000             B0001
                                          
*/

// to renumber old->new nodes
static const std::array<int,8> googleNodes =
{ 0, 1, 3, 2, 4, 5, 7, 6};

// google edge numeration
//static constexpr int kEdges[12][3] = {
//    {0, 1, 0}, {2, 3, 0}, {4, 5, 0}, {6, 7, 0},
//    {0, 2, 1}, {1, 3, 1}, {4, 6, 1}, {5, 7, 1},
//    {0, 4, 2}, {1, 5, 2}, {2, 6, 2}, {3, 7, 2}
//};

static const std::array<std::array<int,2>,12> googleEdges =
{{
  {0,1},
  {3,2},
  {4,5},
  {7,6},

  {0,3},
  {1,2},
  {4,7},
  {5,6},

  {0,4},
  {1,5},
  {3,7},
  {2,6}
}};


template <typename T> class DualQuadGenerator {
public:
    // Quad (result)
    struct DualQuad {
        uint32_t v[4];
        bool is_triangle = false; // True when two adjacent octree quadrants share one coarse leaf
    };

    // Lightweight interface to hook into your existing octree structure
    struct OctreeLeaf {
        TPoint<T> min_pt;
        TPoint<T> max_pt;
        int level;                  // Refinement depth (root = 0, deeper = larger integer)
        T corner_sdf[8];            // SDF at the 8 corners: bit 0 = +X, bit 1 = +Y, bit 2 = +Z
        uint32_t dual_vertex_id;    // Index of QEF vertex solved for this leaf
        IPosition cellpos;          // cell position within octree
    };

    // Generates all watertight dual quads (and transition triangles) across active leaves.
    static std::vector<DualQuad> generate(
        const std::vector<OctreeLeaf>& leaves,
        OOctree &otree, int reflevel, std::map<IPosition,uint32_t,IPosCompare> &centre_to_idx)
    {
        std::vector<DualQuad> quads;
        quads.reserve(leaves.size() * 2);

        // Standard 12 edges of a cell: {corner0, corner1, axis (0=X, 1=Y, 2=Z)}
        // Corner indexing: idx = (ix) | (iy << 1) | (iz << 2)
        static constexpr int kEdges[12][3] = {
            // 4 edges parallel to X-axis (axis = 0)
            {0, 1, 0}, {2, 3, 0}, {4, 5, 0}, {6, 7, 0},
            // 4 edges parallel to Y-axis (axis = 1)
            {0, 2, 1}, {1, 3, 1}, {4, 6, 1}, {5, 7, 1},
            // 4 edges parallel to Z-axis (axis = 2)
            {0, 4, 2}, {1, 5, 2}, {2, 6, 2}, {3, 7, 2}
        };

        // Tangential axes (u, v) forming a right-handed basis (u, v, axis) for each edge axis:
        // axis = 0 (X) -> u = Y (1), v = Z (2)
        // axis = 1 (Y) -> u = Z (2), v = X (0)
        // axis = 2 (Z) -> u = X (0), v = Y (1)
        static constexpr int kTangentU[3] = {1, 2, 0};
        static constexpr int kTangentV[3] = {2, 0, 1};

        // 4 quadrant sign offsets around the edge in (u, v) plane in CCW order
        static constexpr int kQuadOffsets[4][2] = {
            {-1, -1},
            {+1, -1},
            {+1, +1},
            {-1, +1}
        };

        for (int32_t leaf_idx = 0; leaf_idx < static_cast<int32_t>(leaves.size()); ++leaf_idx) {
            const OctreeLeaf& leaf = leaves[leaf_idx];
            const TPoint<T> cell_size = leaf.max_pt - leaf.min_pt;

            // Small epsilon scaled to cell size to step cleanly across faces/edges
            const T eps = 1e-4 * std::min({cell_size.X, cell_size.Y, cell_size.Z});

            for (int e = 0; e < 12; ++e) {
                const int c0 = kEdges[e][0];
                const int c1 = kEdges[e][1];
                const int axis = kEdges[e][2];

                const T s0 = leaf.corner_sdf[c0];
                const T s1 = leaf.corner_sdf[c1];

                // Check for sign change (treat exact 0.0 as positive/outside)
                const bool inside0 = (s0 < 0.0);
                const bool inside1 = (s1 < 0.0);
                if (inside0 == inside1) continue;

                // Compute edge midpoint
                const TPoint<T> p0 = cornerPos(leaf, c0);
                const TPoint<T> p1 = cornerPos(leaf, c1);
                const TPoint<T> mid = (p0 + p1) * 0.5;

                // Query the 4 leaf cells sharing this edge
                const int u_axis = kTangentU[axis];
                const int v_axis = kTangentV[axis];

                int32_t neighbor_leaves[4];
                int max_level = leaf.level;
                int owner_leaf = leaf_idx;
                bool out_of_bounds = false;

                for (int q = 0; q < 4; ++q) {
                    TPoint<T> probe = mid;
                    setCoord(probe, u_axis, getCoord(probe, u_axis) + kQuadOffsets[q][0] * eps);
                    setCoord(probe, v_axis, getCoord(probe, v_axis) + kQuadOffsets[q][1] * eps);

                    IPosition centre;
                    bool found = otree.findCellCentreAndCheck(probe,reflevel,centre);

                    int32_t n_idx = -1;
                    if (found)
                    {
                      auto ptr = centre_to_idx.find(centre);
                      n_idx = (ptr == centre_to_idx.end()) ? -1 : (ptr->second);
    
                      if (n_idx < 0) {
                          out_of_bounds = true;
                          break;
                      }
                    } else
                    {
                        out_of_bounds = true;
                        break;
                    }

                    neighbor_leaves[q] = n_idx;

                    // Track finest level & lowest leaf index to uniquely own this minimal edge
                    const int n_lvl = leaves[n_idx].level;
                    if (n_lvl > max_level || (n_lvl == max_level && n_idx < owner_leaf)) {
                        max_level = n_lvl;
                        owner_leaf = n_idx;
                    }
                }

                // Skip if edge touches domain boundary, is not minimal, or is owned by another leaf
                if (out_of_bounds || owner_leaf != leaf_idx) {
                    continue;
                }

                // Collect dual vertex IDs in CCW order around +axis
                uint32_t raw_v[4] = {
                    leaves[neighbor_leaves[0]].dual_vertex_id,
                    leaves[neighbor_leaves[1]].dual_vertex_id,
                    leaves[neighbor_leaves[2]].dual_vertex_id,
                    leaves[neighbor_leaves[3]].dual_vertex_id
                };

                // Collapse consecutive duplicates (occurs at 2:1 octree refinement transitions)
                uint32_t poly[4];
                int count = 0;
                for (int q = 0; q < 4; ++q) {
                    if (count == 0 || raw_v[q] != poly[count - 1]) {
                        poly[count++] = raw_v[q];
                    }
                }
                if (count > 1 && poly[count - 1] == poly[0]) {
                    --count;
                }

                if (count < 3) continue; // Degenerate

                // Winding order:
                // Edge runs from c0 -> c1 along +axis.
                // If c0 is inside (< 0) and c1 is outside (>= 0), normal should point along +axis (CCW).
                // If c0 is outside and c1 is inside, reverse winding so normal points along -axis.
                DualQuad dq{};
                if (inside0) {
                    for (int i = 0; i < count; ++i) dq.v[i] = poly[i];
                } else {
                    for (int i = 0; i < count; ++i) dq.v[i] = poly[count - 1 - i];
                }

                if (count == 3) {
                    dq.v[3] = dq.v[2];
                    dq.is_triangle = true;
                }
                quads.push_back(dq);
            }
        }

        return quads;
    }

private:
    static TPoint<T> cornerPos(const OctreeLeaf& leaf, int corner_idx) {
        return {
            (corner_idx & 1) ? leaf.max_pt.X : leaf.min_pt.X,
            (corner_idx & 2) ? leaf.max_pt.Y : leaf.min_pt.Y,
            (corner_idx & 4) ? leaf.max_pt.Z : leaf.min_pt.Z
        };
    }

    static T getCoord(const TPoint<T>& v, int axis) {
        return (axis == 0) ? v.X : ((axis == 1) ? v.Y : v.Z);
    }

    static void setCoord(TPoint<T>& v, int axis, T val) {
        if (axis == 0) v.X = val;
        else if (axis == 1) v.Y = val;
        else v.Z = val;
    }
};
