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

                              // class header
#include "THexes.h"

#include <assert.h>
#include <iostream>

using namespace std;

/*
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
                                     
*/

// Hex geometry is stored in TTriangles as 12 triangles. We need to extract hex 8 nodes
// from this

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

const std::array<int,8> triHexNodes = {
  1,6,7,0,2,11,8,5
};