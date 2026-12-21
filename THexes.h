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
                              
#include "tbasics.h"
#include "TTriangles.h"
#include "TMatrix.h"

#include <array>

using namespace std;

/* 
  Make a hex from triangles.

  Hex face numeration :
                          (7)---------------(6)
                          /|                /|    
                         / |      5        / |     
                        /  |              /  |          
                      (4)-----------3---(5)  |    
       K(Z)            |   |             |   |     
                       | 0 |             | 1 |    
       |    J(Y)       |   |             |   |
       |               |  (3)----2-------|--(2)
       |  /            |  /              |  / 
       | /             | /        4      | /
       |/              |/                |/
       *------ I(X)   (0)---------------(1)
     
const std::array<std::array<int,3>,12> faceTris = {{
  {3,0,4},
  {3,4,7},
  {1,2,6},
  {1,6,5},
  {0,1,5},
  {0,5,4},
  {2,3,7},
  {2,7,6},
  {3,2,1},
  {3,1,0},
  {4,5,6},
  {4,6,7}
}};
                                     
*/

extern const std::array<std::array<int,3>,12> faceTris;
extern const std::array<int,8> triHexNodes;

/** Every 12 triangles make a hex. */
template <typename T> struct THexes : TTriangles<T> {

  THexes() { TTriangles<T>(); };

  // Consistent with faceTris triangle node numeration, see OOctree.cpp
  void addHex(std::array<TPoint<T>,8>& nodes, const T tolerance)
  {
    for (size_t i = 0; i < 12; i++)
    {
      TTriangles<T>::addTri(nodes[faceTris[i][0]],nodes[faceTris[i][1]],nodes[faceTris[i][2]],tolerance);
    }
    assert(TTriangles<T>::corners.size() % 36 == 0);
  }

  /** Get number of hexes. */
  size_t numHexes() const
  {
    assert(TTriangles<T>::corners.size() % 36 == 0);
    return TTriangles<T>::corners.size() / 36;
  }

  /** Get hex coordinates. */
  Matrix<T,8,3> hexCoords(const size_t hexNumber) const
  {
    Matrix<T,8,3> m;

    size_t hexPos = hexNumber * 36;
    for (int i = 0; i < 8; i++)
    {
      m[i][0] = TTriangles<T>::coords[TTriangles<T>::corners[hexPos + triHexNodes[i]]].X;
      m[i][1] = TTriangles<T>::coords[TTriangles<T>::corners[hexPos + triHexNodes[i]]].Y;
      m[i][2] = TTriangles<T>::coords[TTriangles<T>::corners[hexPos + triHexNodes[i]]].Z;
    }

    return m;
  }

  /** Get hex nodes. */
  std::array<TPoint<T>,8> hexNodes(const size_t hexNumber) const
  {
    std::array<TPoint<T>,8> nodes;

    size_t hexPos = hexNumber * 36;
    for (int i = 0; i < 8; i++)
    {
      nodes[i] = TTriangles<T>::coords[TTriangles<T>::corners[hexPos + triHexNodes[i]]];
    }

    return nodes;
  }

};