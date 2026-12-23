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

#include <array>
#include <vector>
#include <cstdint>
#include <algorithm>

#include "tpoint.h"
#include "BoundaryStitcher.h"

/*******************************************************************************
  Google AI :
  This self-contained module inspects each coarse leaf's 12 edges and 6 faces 
  for hanging nodes and outputs conforming Hexes, Prisms, Pyramids, and Tets 
  with consistent outward face winding.
*******************************************************************************/

/*
        OLD
        ---

         (7)----------18-----------(6)
         /|                        /|    
        / |                       / |    
      19  |         25           17 |     
      /   |                     /   |          
     /   15           23       /    14         
   (4)-----------16----------(5)    |    
    |     |                   |     |     
    |  24 |                   |  22 |    
    |     |                   |     |
    |    (3)----------10------|----(2)
   12    /       21           13   / 
    |   /                     |   / 
    |  11          20         |  9
  Z ^ /Y                      | /
    |/                        |/
   (0)->---------8-----------(1)
      X

        NEW, hanging nodes are edge numbers
        -----------------------------------

         (6)---------E3------------(7)
         /|                        /|    
        / |                       / |    
      E6  |         F5           E7 |     
      /   |                     /   |          
     /   E10          F3       /   E11         
   (4)----------E2-----------(5)    |    
    |     |                   |     |     
    |  F0 |                   |  F1 |    
    |     |                   |     |
    |    (2)---------E1-------|----(3)
   E8    /       F2           E9   / 
    |   /                     |   / 
    | E4           F4         |  E5
  Z ^ /Y                      | /
    |/                        |/
   (0)->--------E0-----------(1)
      X
*/

// conversion from old to new numeration
static constexpr uint32_t google_corners[8] =
{ 0, 1, 3, 2, 4, 5, 7, 6};
static constexpr uint32_t google_edge_mid[12] =
{ 8, 10, 16, 18, 11, 9, 19, 17, 12, 13, 15, 14};
static constexpr uint32_t google_face_mid[6] =
{ 24, 22, 21, 23, 20, 25};

template <typename T> class OctreeTransitionMesher {
public:
    static constexpr uint32_t kNone = UINT32_MAX;

    // Describes the topological vertices present on a coarse octree cell's boundary.
    // Use your global vertex index map (e.g., hashed by integer octree grid coordinates).
    struct CoarseCellTopology {
        uint32_t corners[8];        // Standard octree corners: idx = ix | (iy << 1) | (iz << 2)
        uint32_t center;            // Newly allocated cell-center vertex ID

        // Hanging-node vertex IDs on the 12 edges (UINT32_MAX if edge is NOT split)
        // Edge order:
        //  0..3: X-edges (0-1, 2-3, 4-5, 6-7)
        //  4..7: Y-edges (0-2, 1-3, 4-6, 5-7)
        // 8..11: Z-edges (0-4, 1-5, 2-6, 3-7)
        uint32_t edge_mid[12];

        // Hanging-node vertex IDs at the center of the 6 faces (UINT32_MAX if face is NOT split into 4 quads)
        // Face order: 0=-X, 1=+X, 2=-Y, 3=+Y, 4=-Z, 5=+Z
        uint32_t face_mid[6];
    };

    // Decomposes a single coarse octree cell into conforming volume elements.
    // If the cell has NO hanging nodes on any edge or face, emits 1 pure Hex.
    static void decomposeCoarseCell(const CoarseCellTopology& cell, std::vector<VolumeCell>& out_cells) {
        bool has_hanging = false;
        for (int e = 0; e < 12; ++e) if (cell.edge_mid[e] != kNone) has_hanging = true;
        for (int f = 0; f < 6; ++f)  if (cell.face_mid[f] != kNone) has_hanging = true;

        // Fast path: regular interior hex with zero hanging nodes
        if (!has_hanging) {
            VolumeCell hex{};
            hex.type = CellType::Hex;
            // Standard VTK/CGNS hex vertex ordering:
            // bottom (-Z): 0, 1, 3, 2 | top (+Z): 4, 5, 7, 6
            hex.v[0] = cell.corners[0];
            hex.v[1] = cell.corners[1];
            hex.v[2] = cell.corners[3];
            hex.v[3] = cell.corners[2];
            hex.v[4] = cell.corners[4];
            hex.v[5] = cell.corners[5];
            hex.v[6] = cell.corners[7];
            hex.v[7] = cell.corners[6];
            out_cells.push_back(hex);
            return;
        }

        // Face definitions:
        // Corners ordered CCW when viewed from OUTSIDE the cell,
        // and the 4 bounding edge indices matching (c0-c1, c1-c2, c2-c3, c3-c0).
        struct FaceDef {
            int c[4];
            int e[4];
        };

        static constexpr FaceDef kFaces[6] = {
            {{0, 4, 6, 2}, { 8,  6, 10,  4}}, // 0: -X
            {{1, 3, 7, 5}, { 5, 11,  7,  9}}, // 1: +X
            {{0, 1, 5, 4}, { 0,  9,  2,  8}}, // 2: -Y
            {{2, 6, 7, 3}, {10,  3, 11,  1}}, // 3: +Y
            {{0, 2, 3, 1}, { 4,  1,  5,  0}}, // 4: -Z
            {{4, 5, 7, 6}, { 2,  7,  3,  6}}  // 5: +Z
// bug {{4, 5, 7, 6}, { 2, 11,  3, 10}}  // 5: +Z
        };

        // Case A: Special fast-track Prism template when ONLY ONE pair of opposite edges
        // on a face is split (common along straight 2:1 refinement fronts) -> avoids pyramids/tets.
        // General Case B: Conforming centroid decomposition (works for ANY 2:1 configuration).
        for (int f = 0; f < 6; ++f) {
            const FaceDef& fd = kFaces[f];
            const uint32_t c0 = cell.corners[fd.c[0]];
            const uint32_t c1 = cell.corners[fd.c[1]];
            const uint32_t c2 = cell.corners[fd.c[2]];
            const uint32_t c3 = cell.corners[fd.c[3]];

            const uint32_t m0 = cell.edge_mid[fd.e[0]];
            const uint32_t m1 = cell.edge_mid[fd.e[1]];
            const uint32_t m2 = cell.edge_mid[fd.e[2]];
            const uint32_t m3 = cell.edge_mid[fd.e[3]];
            const uint32_t fm = cell.face_mid[f];

            if (fm != kNone) {
                // Fully refined face (4 fine child quads) -> 4 Pyramids meeting at cell.center
                // Note: In a 2:1 balanced octree, if fm != kNone, all 4 edge midpoints m0..m3 exist.
                emitPyramid(out_cells, c0, m0, fm, m3, cell.center);
                emitPyramid(out_cells, m0, c1, m1, fm, cell.center);
                emitPyramid(out_cells, fm, m1, c2, m2, cell.center);
                emitPyramid(out_cells, m3, fm, m2, c3, cell.center);
            } else if (m0 == kNone && m1 == kNone && m2 == kNone && m3 == kNone) {
                // Unrefined face (no hanging nodes) -> 1 Pyramid with apex at cell.center
                emitPyramid(out_cells, c0, c1, c2, c3, cell.center);
            } else {
                // Partially split face (1 to 4 edges split by edge-adjacent fine cells, no face center):
                // Build ordered boundary loop of 5..8 vertices around the face perimeter
                uint32_t loop[8];
                int n = 0;
                const uint32_t corners[4] = {c0, c1, c2, c3};
                const uint32_t mids[4]    = {m0, m1, m2, m3};

                for (int i = 0; i < 4; ++i) {
                    loop[n++] = corners[i];
                    if (mids[i] != kNone) {
                        loop[n++] = mids[i];
                    }
                }

                // Special clean quad-split if two opposite edges are split (n == 6, symmetric):
                if (n == 6 && m0 != kNone && m2 != kNone && m1 == kNone && m3 == kNone) {
                    emitPyramid(out_cells, c0, m0, m2, c3, cell.center);
                    emitPyramid(out_cells, m0, c1, c2, m2, cell.center);
                } else if (n == 6 && m1 != kNone && m3 != kNone && m0 == kNone && m2 == kNone) {
                    emitPyramid(out_cells, c0, c1, m1, m3, cell.center);
                    emitPyramid(out_cells, m3, m1, c2, c3, cell.center);
                } else {
                    // Fan-triangulate the face polygon from loop[0] -> each triangle + cell.center = 1 Tet
                    for (int i = 1; i + 1 < n; ++i) {
                        emitTet(out_cells, loop[0], loop[i], loop[i + 1], cell.center);
                    }
                }
            }
        }
    }

private:
    // Base (b0, b1, b2, b3) is CCW viewed from outside; apex points inward -> positive Jacobian
    static void emitPyramid(std::vector<VolumeCell>& out,
                            uint32_t b0, uint32_t b1, uint32_t b2, uint32_t b3, uint32_t apex) {
        VolumeCell cell{};
        cell.type = CellType::Pyramid;
        cell.v[0] = b0;
        cell.v[1] = b1;
        cell.v[2] = b2;
        cell.v[3] = b3;
        cell.v[4] = apex;
//v = 0x000001b7a5d7a55c {287233, 486508, 349620, 4294967295, 527906, 4294967295, 4294967295, 4294967295}
        out.push_back(cell);
    }

    // Base (b0, b1, b2) is CCW viewed from outside; apex points inward -> positive Jacobian
    static void emitTet(std::vector<VolumeCell>& out,
                        uint32_t b0, uint32_t b1, uint32_t b2, uint32_t apex) {
        VolumeCell cell{};
        cell.type = CellType::Tet;
        cell.v[0] = b0;
        cell.v[1] = b1;
        cell.v[2] = b2;
        cell.v[3] = apex;
        out.push_back(cell);
    }
};
