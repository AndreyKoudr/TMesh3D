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
#include <cstdint>
#include <algorithm>

#include "tpoint.h"


/*******************************************************************************
  Google AI : 
  To stitch your Dual Contouring (DC) surface mesh directly into your interior 
  octree volume mesh without gaps or T-junctions, use the Primal-Dual Grid 
  Duality property: every octree grid vertex strictly inside your domain is dual 
  to a hexahedral cell in the dual mesh, and every minimal sign-changing octree 
  edge connects a domain-side primal node to an opposite-side primal node.
*******************************************************************************/

enum class CellType : uint8_t {
    Hex     = 8,
    Prism   = 6,
    Pyramid = 5,
    Tet     = 4
};

struct VolumeCell {
    CellType type;
    uint32_t v[8] = {UINT32_MAX,UINT32_MAX,UINT32_MAX,UINT32_MAX,UINT32_MAX,UINT32_MAX,UINT32_MAX,UINT32_MAX};
};

template <typename T> class BoundaryStitcher {
public:

    struct StitchedLeaf {
        TPoint<T> min_pt;
        TPoint<T> max_pt;
        int level;
        T corner_sdf[8];
        uint32_t corner_ids[8];     // Global vertex IDs of the 8 octree corners
        uint32_t qef_vertex_id;     // Valid if leaf crosses the surface (UINT32_MAX otherwise)

        uint32_t fluid_anchor_id;   // Fluid-side anchor vertex for buffer leaves (see step 1 below)
    };

    static constexpr uint32_t kNone = UINT32_MAX;

    // Step 1: For every surface-crossing leaf (qef_vertex_id != kNone), create one
    // fluid-side anchor vertex positioned at the average of its strictly-fluid corners
    // (sdf > 0). This guarantees the buffer hex/prism always has positive volume.
    static void buildFluidAnchors(std::vector<StitchedLeaf>& leaves, std::vector<TPoint<T>>& global_verts) {
        for (auto& leaf : leaves) {
            if (leaf.qef_vertex_id == kNone) {
                leaf.fluid_anchor_id = kNone;
                continue;
            }

            TPoint<T> sum{};
            int fluid_count = 0;
            for (int c = 0; c < 8; ++c) {
                if (leaf.corner_sdf[c] >= 0.0) { // Outside / fluid side
                    sum = sum + cornerPos(leaf, c);
                    ++fluid_count;
                }
            }

#if 1 // Fix for flat pyramids
            // Inside buildFluidAnchors():
            TPoint<T> fluid_avg = sum * (1.0 / static_cast<double>(fluid_count));
            const TPoint<T>& qef_pos = global_verts[leaf.qef_vertex_id];

            // Blend 30% toward the QEF vertex so the anchor NEVER lies coplanar on an outer octree face
            TPoint<T> anchor_pos = fluid_avg * 0.70 + qef_pos * 0.30;
#else
            TPoint<T> anchor_pos = (fluid_count > 0)
                ? sum * (1.0 / static_cast<T>(fluid_count))
                : (leaf.min_pt + leaf.max_pt) * 0.5;
#endif

            leaf.fluid_anchor_id = static_cast<uint32_t>(global_verts.size());
            global_verts.push_back(anchor_pos);
        }
    }

    // Step 2: Emit boundary-layer Hexes & Prisms across every minimal sign-changing edge,
    // and transition Pyramids/Tets connecting each buffer leaf's fluid_anchor_id to its
    // exposed pure-fluid octree faces.
    static void stitchBoundaryLayer(
        const std::vector<StitchedLeaf>& leaves,
        OOctree &otree, int reflevel, std::map<IPosition,uint32_t,IPosCompare> &centre_to_idx,
        std::vector<VolumeCell>& out_cells)
    {
        static constexpr int kEdges[12][3] = {
            {0, 1, 0}, {2, 3, 0}, {4, 5, 0}, {6, 7, 0},
            {0, 2, 1}, {1, 3, 1}, {4, 6, 1}, {5, 7, 1},
            {0, 4, 2}, {1, 5, 2}, {2, 6, 2}, {3, 7, 2}
        };
        static constexpr int kTangentU[3] = {1, 2, 0};
        static constexpr int kTangentV[3] = {2, 0, 1};
        static constexpr int kQuadOffsets[4][2] = {{-1, -1}, {+1, -1}, {+1, +1}, {-1, +1}};

        // Face definitions (CCW viewed from outside)
        static constexpr int kFaceCorners[6][4] = {
            {0, 4, 6, 2}, // 0: -X
            {1, 3, 7, 5}, // 1: +X
            {0, 1, 5, 4}, // 2: -Y
            {2, 6, 7, 3}, // 3: +Y
            {0, 2, 3, 1}, // 4: -Z
            {4, 5, 7, 6}  // 5: +Z
        };

        for (int32_t idx = 0; idx < static_cast<int32_t>(leaves.size()); ++idx) {
            const StitchedLeaf& leaf = leaves[idx];
            if (leaf.qef_vertex_id == kNone) continue; // Only process surface-crossing leaves

            const TPoint<T> sz = leaf.max_pt - leaf.min_pt;
            const T eps = 1e-4 * std::min({sz.X, sz.Y, sz.Z});

            // A) Emit boundary-layer Hexes / Prisms across minimal sign-changing edges
            for (int e = 0; e < 12; ++e) {
                const int c0 = kEdges[e][0];
                const int c1 = kEdges[e][1];
                const int axis = kEdges[e][2];

                const bool solid0 = (leaf.corner_sdf[c0] < 0.0);
                const bool solid1 = (leaf.corner_sdf[c1] < 0.0);
                if (solid0 == solid1) continue;

                const TPoint<T> mid = (cornerPos(leaf, c0) + cornerPos(leaf, c1)) * 0.5;
                const int u_ax = kTangentU[axis];
                const int v_ax = kTangentV[axis];

                int32_t n_leaves[4];
                int max_lvl = leaf.level;
                int32_t owner = idx;
                bool oob = false;

                for (int q = 0; q < 4; ++q) {
                    TPoint<T> probe = mid;
                    setCoord(probe, u_ax, getCoord(probe, u_ax) + kQuadOffsets[q][0] * eps);
                    setCoord(probe, v_ax, getCoord(probe, v_ax) + kQuadOffsets[q][1] * eps);
#if 1
                    IPosition centre;
                    bool found = otree.findCellCentreAndCheck(probe,reflevel,centre);

                    int32_t nid = -1;
                    if (found)
                    {
                      auto ptr = centre_to_idx.find(centre);
                      nid = (ptr == centre_to_idx.end()) ? -1 : (ptr->second);
                    }
#else
                    const int32_t nid = locate_leaf(probe, user_data);
#endif
                    if (nid < 0 || leaves[nid].qef_vertex_id == kNone) {
                        oob = true;
                        break;
                    }

                    n_leaves[q] = nid;
                    if (leaves[nid].level > max_lvl || (leaves[nid].level == max_lvl && nid < owner)) {
                        max_lvl = leaves[nid].level;
                        owner = nid;
                    }
                }
                if (oob || owner != idx) continue;

                // Collect paired (surface_qef_id, fluid_anchor_id) around the edge in CCW order
                uint32_t surf_ring[4], fluid_ring[4];
                int count = 0;
                for (int q = 0; q < 4; ++q) {
                    const uint32_t sq = leaves[n_leaves[q]].qef_vertex_id;
                    const uint32_t fa = leaves[n_leaves[q]].fluid_anchor_id;
                    if (count == 0 || sq != surf_ring[count - 1]) {
                        surf_ring[count] = sq;
                        fluid_ring[count] = fa;
                        ++count;
                    }
                }
                if (count > 1 && surf_ring[count - 1] == surf_ring[0]) {
                    --count;
                }
                if (count < 3) continue;

                // Orient so bottom = surface quad (CCW outward) and top = fluid anchor quad
                if (!solid0) {
                    std::reverse(surf_ring, surf_ring + count);
                    std::reverse(fluid_ring, fluid_ring + count);
                }

                if (count == 4) {
                    VolumeCell hex{};
                    hex.type = CellType::Hex;
                    hex.v[0] = surf_ring[0];  hex.v[1] = surf_ring[1];
                    hex.v[2] = surf_ring[2];  hex.v[3] = surf_ring[3];
                    hex.v[4] = fluid_ring[0]; hex.v[5] = fluid_ring[1];
                    hex.v[6] = fluid_ring[2]; hex.v[7] = fluid_ring[3];
                    out_cells.push_back(hex);
                } else {
                    VolumeCell prism{};
                    prism.type = CellType::Prism;
                    prism.v[0] = surf_ring[0];  prism.v[1] = surf_ring[1];  prism.v[2] = surf_ring[2];
                    prism.v[3] = fluid_ring[0]; prism.v[4] = fluid_ring[1]; prism.v[5] = fluid_ring[2];
                    out_cells.push_back(prism);
                }
            }

            // B) Stitch each buffer leaf's fluid_anchor_id to any face of this leaf whose
            //    4 corners are strictly on the fluid side (sdf >= 0), sealing the interface
            //    to the pure-fluid octree cells via conforming Pyramids.
            for (int f = 0; f < 6; ++f) {
                bool all_fluid = true;
                for (int k = 0; k < 4; ++k) {
                    if (leaf.corner_sdf[kFaceCorners[f][k]] < 0.0) {
                        all_fluid = false;
                        break;
                    }
                }
                if (!all_fluid) continue;

                VolumeCell pyr{};
                pyr.type = CellType::Pyramid;
                pyr.v[0] = leaf.corner_ids[kFaceCorners[f][0]];
                pyr.v[1] = leaf.corner_ids[kFaceCorners[f][1]];
                pyr.v[2] = leaf.corner_ids[kFaceCorners[f][2]];
                pyr.v[3] = leaf.corner_ids[kFaceCorners[f][3]];
                pyr.v[4] = leaf.fluid_anchor_id;
                out_cells.push_back(pyr);
            }
        }
    }

private:
    static TPoint<T> cornerPos(const StitchedLeaf& leaf, int c) {
        return {
            (c & 1) ? leaf.max_pt.X : leaf.min_pt.X,
            (c & 2) ? leaf.max_pt.Y : leaf.min_pt.Y,
            (c & 4) ? leaf.max_pt.Z : leaf.min_pt.Z
        };
    }
    static T getCoord(const TPoint<T>& v, int a) { return (a == 0) ? v.X : ((a == 1) ? v.Y : v.Z); }
    static void setCoord(TPoint<T>& v, int a, T val) {
        if (a == 0) v.X = val; else if (a == 1) v.Y = val; else v.Z = val;
    }
};
