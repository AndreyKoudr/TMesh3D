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

#include "TCAD.h"

#include "Conforming3D.h"
#include "OOctree.h"
#include "OctreeAndTriangles.h"

#include <ctime>
#include <random>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <numeric>
#include <iostream>
#include <limits>
#include <chrono>
#include <assert.h>

/*******************************************************************************
  Superfast 3D mesh generation
*******************************************************************************/

/**** INPUT *******************************************************************/

// save debug info
#define SAVE_DEBUG

#ifdef NDEBUG
  //!!!!!!! #undef SAVE_DEBUG
#endif

// Volute STL file, normals are outside, not inside
#define VOLUTE_FILENAME "Volute.STL"

// raster cells will refined to max REFINE_MAX, very important!
// we use uniform background cells for particle positions, but refine level > 1
// to calculate volume, classify inside/outside cells and find inner place 
// places for original particles
#define REFINE_MAX 3 //!!!!!!!!

// octree max level
#define MAX_LEVEL 10

// Box expansion coefficient
#define EXPAND_COEF 1.1

// Real value type
#define T OREAL

/*****************************************************************************/

using namespace tcad;
using namespace std;
using namespace chrono;

int main()
{
  // start hight-res timer
  high_resolution_clock::time_point t1,t2;
  t1 = high_resolution_clock::now();

  // load geometry STL file (solid) with a volute lid from Volute.stl;
  std::string partname;
  bool binary;
  TTriangles<OREAL> atris;

  OREAL tolerance = 0.0;
  bool ok = atris.loadSTL(VOLUTE_FILENAME,partname,binary,tolerance,OREAL(0.0),OREAL(0.0));

  // make normals point inside
  atris.flipNormals();

  #ifdef SAVE_DEBUG
    atris.saveSTL(DEBUG_DIR + "original.stl","Octree",true);
  #endif

  // octree
  OOctree otree;
  int inindex = 1; 
  int outindex = 2;

  // background cell size
  T cell_size = atris.maxSize() * 0.1;
  makeOctreeFromTriangles<T>(atris,otree,cell_size,REFINE_MAX,inindex,outindex,
    MAX_LEVEL,EXPAND_COEF);

  cout << endl << "Press ENTER to exit..." << endl;
  getchar();
}
