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
#include <string>
#include <fstream>
#include <cstdint>
#include <algorithm>

#include "tpoint.h"
#include "BoundaryStitcher.h"
#include "TTriangles.h"


/*******************************************************************************
  Export to VTK
*******************************************************************************/

// Legacy VTK binary requires big-endian byte order on x86/ARM little-endian CPUs
template <typename T>
inline T toBigEndian(T val) {
    auto* bytes = reinterpret_cast<uint8_t*>(&val);
    std::reverse(bytes, bytes + sizeof(T));
    return val;
}

template <typename T> bool exportVTKBinary(const std::string& filename,
                            const std::vector<TPoint<T>>& vertices,
                            const std::vector<VolumeCell>& cells)
{
    std::ofstream out(filename, std::ios::binary);
    if (!out) return false;

    // 1. ASCII Header
    out << "# vtk DataFile Version 3.0\n"
        << "Hex-Dominant Octree Mesh\n"
        << "BINARY\n"
        << "DATASET UNSTRUCTURED_GRID\n"
        << "POINTS " << vertices.size() << " double\n";

    // 2. Binary Points (big-endian double x, y, z)
    for (const auto& p : vertices) {
        double xyz[3] = {toBigEndian(p.X), toBigEndian(p.Y), toBigEndian(p.Z)};
        out.write(reinterpret_cast<const char*>(xyz), sizeof(xyz));
    }

    // 3. Binary Cells: [count, v0, v1, ...] as big-endian int32_t
    int64_t total_ints = 0;
    for (const auto& c : cells) total_ints += 1 + static_cast<int>(c.type);

    out << "\nCELLS " << cells.size() << " " << total_ints << "\n";
    for (const auto& c : cells) {
        const int n = static_cast<int>(c.type);
        int32_t buf[9];
        buf[0] = toBigEndian(static_cast<int32_t>(n));
        for (int i = 0; i < n; ++i) {
            buf[i + 1] = toBigEndian(static_cast<int32_t>(c.v[i]));
        }
        out.write(reinterpret_cast<const char*>(buf), (n + 1) * sizeof(int32_t));
    }

    // 4. Binary Cell Types (big-endian int32_t VTK type IDs)
    out << "\nCELL_TYPES " << cells.size() << "\n";
    for (const auto& c : cells) {
        int32_t vtk_type = 10; // VTK_TETRA
        if (c.type == CellType::Hex)          vtk_type = 12; // VTK_HEXAHEDRON
        else if (c.type == CellType::Prism)   vtk_type = 13; // VTK_WEDGE
        else if (c.type == CellType::Pyramid) vtk_type = 14; // VTK_PYRAMID
        vtk_type = toBigEndian(vtk_type);
        out.write(reinterpret_cast<const char*>(&vtk_type), sizeof(int32_t));
    }

    return out.good();
}

/**
        Google  
                           6-----------------7 
                          /|                /|    
                         / |               / |     
                        /  |              /  |          
                       4-----------------5   |   
       Z               |   |             |   |     
                       |   |             |   |    
       |    Y          |   |             |   |
       |               |   2-----------------3 
       |  /            |  /              |  / 
       | /             | /               | / 
       |/              |/                |/
       *------ X       0-----------------1

        Actual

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

*/

static constexpr uint32_t google_hex_tris[12][3] =
{
#if 1
  {3,0,4},{3,4,7},{1,2,6},{1,6,5},
  {0,1,5},{0,5,4},{2,3,7},{2,7,6},
  {3,2,1},{3,1,0},{4,5,6},{4,6,7}
#else
  {2,0,4},{2,4,6},{1,3,7},{1,7,5},
  {0,1,5},{0,5,4},{3,2,6},{3,6,7},
  {2,3,1},{2,1,0},{4,5,7},{4,7,6}
#endif
};

/*
  Base (b0, b1, b2) is CCW viewed from outside; apex points inward -> positive Jacobian

                *3

    

                *1    
               base
          *0         *2
*/

static constexpr uint32_t google_tetra_tris[4][3] =
{
  {0,1,2},{0,2,3},{2,1,3},{1,0,3}
};

/*
  Base (b0, b1, b2, b3) is CCW viewed from outside; apex points inward -> positive Jacobian

                     *4

    

                *1         *2
                  base
          *0          *3
*/

static constexpr uint32_t google_pyramid_tris[6][3] =
{
  {0,1,3},{1,2,3},{0,3,4},{3,2,4},{2,1,4},{1,0,4}
};

/*
                *5        
               base
          *3          *4




                *1         
               base
          *0          *2
*/

static constexpr uint32_t google_prism_tris[8][3] =
{
  {0,1,2},{3,4,5},
  {0,2,3},{0,4,3},
  {2,1,4},{1,5,4},
  {1,0,3},{1,3,5},
};

template <typename T> void meshToTriangles(const std::vector<TPoint<T>>& vertices,
  const std::vector<VolumeCell>& cells, TTriangles<T>& tris)
{
  for (auto &c : cells)
  {
    if (c.type == CellType::Hex)
    {
      for (int i = 0; i < 12; i++)
      {
        tris.addTri(vertices[c.v[google_hex_tris[i][0]]],vertices[c.v[google_hex_tris[i][1]]],
          vertices[c.v[google_hex_tris[i][2]]],0.0);
      }
    } else if (c.type == CellType::Prism) // no prisms generated
    {
      for (int i = 0; i < 8; i++)
      {
        tris.addTri(vertices[c.v[google_prism_tris[i][0]]],vertices[c.v[google_prism_tris[i][1]]],
          vertices[c.v[google_prism_tris[i][2]]],0.0);
      }
    } else if (c.type == CellType::Pyramid)
    {
      for (int i = 0; i < 6; i++)
      {
        tris.addTri(vertices[c.v[google_pyramid_tris[i][0]]],vertices[c.v[google_pyramid_tris[i][1]]],
          vertices[c.v[google_pyramid_tris[i][2]]],0.0);
      }
    } else if (c.type == CellType::Tet)
    {
      for (int i = 0; i < 4; i++)
      {
        tris.addTri(vertices[c.v[google_tetra_tris[i][0]]],vertices[c.v[google_tetra_tris[i][1]]],
          vertices[c.v[google_tetra_tris[i][2]]],0.0);
      }
    } 
  }
}
