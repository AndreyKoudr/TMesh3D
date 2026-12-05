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
     
#include <iostream>

#include "tbasics.h"
#include "ttriangles.h"
#include "tbrep.h"
#include "OOctree.h"
#include "HexLinear3D.h"

using namespace std;
using namespace tcad;

// save debug info in files
#define DEBUG_OTRIS

#ifdef NDEBUG
  //!!!!!!! #undef DEBUG_OTRIS
#endif

/** Make octree from triangles. */
template <typename T> void makeOctreeFromTriangles(TTriangles<T> &atris, OOctree &otree, 
  const T cell_size, const int refineLevel, int &inindex, int &outindex,
  const int maxOctreeLevel = 10, T expandCoef = 1.1)
{
  // calculate cuboid and create octree
  std::pair<TPoint<T>,TPoint<T>> minmax = atris.minmax();

  TPoint<T> min = minmax.first;
  TPoint<T> max = minmax.second;
  TPoint<T> dim = (max - min) * 0.5;
  TPoint<T> c = (max + min) * 0.5;
  TPoint<T> omin = c - dim * expandCoef;
  TPoint<T> omax = c + dim * expandCoef;

  // calculate domain size in cells
  TPoint<T> dom = omax - omin;
  int Isize = ROUND(dom.X / cell_size); 
  LIMIT_MIN(Isize,1);
  int Jsize = ROUND(dom.Y / cell_size); 
  LIMIT_MIN(Jsize,1);
  int Ksize = ROUND(dom.Z / cell_size); 
  LIMIT_MIN(Ksize,1);
  int num_cells = Isize * Jsize * Ksize;

  // create background cells (level 0)
  otree.init(omin,omax,Isize,Jsize,Ksize,maxOctreeLevel); 
  otree.createBackground();

  OREAL cellSize = otree.meanRealCellSize(0);

  // save background cells of octree
#ifdef DEBUG_OTRIS
  {
    cout << "Original octree : num cells " << otree.numCells() << 
      ", num nodes " << otree.numNodes() << ", background cell size " << cellSize << endl;

    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(), tris);
    tris.saveSTL(DEBUG_DIR + "originalcells.stl","Octree",true);
  }
#endif

  // final list of smallest raster cells; this is TEMPORARY list outside
  // octree cells
  OCELLS rastercells;

  // rasterise geometry : refine cells cut by geometry surface
  for (int level = 0; level < refineLevel; level++)
  {
    OCELLS cells;
    otree.rasterizeAtLevel(atris,level,true,cells);

  #ifdef DEBUG_OTRIS
    {
      TTriangles<OREAL> tris;
      otree.cellsToTriangles(cells,tris);
      tris.saveSTL(DEBUG_DIR + "rasterised to level " + to_string(level) + ".stl","Octree",true);
    }
  #endif

    // extend rasterised cells by layers of neighbours of same size
    // two calls are necessary to make continuous faces on inner-raster boundary
    otree.addSameSizeNeighbours(cells);
    otree.addSameSizeNeighbours(cells);

  #ifdef DEBUG_OTRIS
    {
      TTriangles<OREAL> tris;
      otree.cellsToTriangles(cells,tris);
      tris.saveSTL(DEBUG_DIR + "rasterised extended to level " + to_string(level) + ".stl","Octree",true);
    }
  #endif

    #ifdef _DEBUG
    for (auto c : cells)
    {
      assert(otree.level(c.first) == level);
    }
  #endif

    // refine extended list of raster cells
    otree.refineCells(cells);

  #ifdef DEBUG_OTRIS
    {
      cout << "Refinement at level " << level << ", num cells " << otree.numCells() << 
        ", num nodes " << otree.numNodes() << endl;

      TTriangles<OREAL> tris;
      otree.cellsToTriangles(otree.cells(),tris);
      tris.saveSTL(DEBUG_DIR + "octree refined to level " + to_string(level) + ".stl","Octree",true);
    }
  #endif

    if (level == refineLevel - 1)
    {
  #ifdef DEBUG_OTRIS
      cout << "Final rasterisation ..." << endl;
  #endif
      otree.rasterizeAtLevel(atris,level + 1,true,rastercells);

  #ifdef DEBUG_OTRIS
      {
        TTriangles<OREAL> tris;
        otree.cellsToTriangles(otree.cells(),tris);
        tris.saveSTL(DEBUG_DIR + "octree refined to level " + to_string(level + 1) + ".stl","Octree",true);
      }
  #endif

      //#ifdef _DEBUG
      //for (auto c : rastercells)
      //{
      //  assert(c.second.data.second >= 0);
      //}
      //#endif

  #ifdef DEBUG_OTRIS
        {
          TTriangles<OREAL> tris;
          otree.cellsToTriangles(rastercells,tris);
          tris.saveSTL(DEBUG_DIR + "raster final at level " + to_string(refineLevel) + ".stl","Octree",true);
        }
  #endif

      // add a level of same size neighbours
      otree.addSameSizeNeighbours(rastercells); 

  #ifdef DEBUG_OTRIS
      {
        TTriangles<OREAL> tris;
        otree.cellsToTriangles(rastercells,tris);
        tris.saveSTL(DEBUG_DIR + "raster final extended at level " + to_string(refineLevel) + ".stl","Octree",true);
      }
  #endif

      //#ifdef _DEBUG
      //for (auto c : rastercells)
      //{
      //  assert(c.second.data.second >= 0);
      //}
      //#endif

    } // last level
  } // loop over resterisation levels

  // we now process final list of raster cells, classify them by type in its data such as
  // 3 - this is raster cell
  // 1 - inside
  // 2 - outside

#ifdef SAVE_DEBUG
  cout << "Classifying cells ..." << endl;
#endif

  otree.classifyCells(rastercells);

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(),3,tris);
    tris.saveSTL(DEBUG_DIR + "raster cells.stl","Octree",true);
  }
#endif

  // get correct in and out indices (outer cells must have bigger size)
  inindex = 1;
  outindex = 2;

  // sizes of inner and outer cells
  std::pair<TPoint<T>,TPoint<T>> minmax1 = otree.minmax(otree.cells(),1);
  std::pair<TPoint<T>,TPoint<T>> minmax2 = otree.minmax(otree.cells(),2);
  OREAL d1 = !(minmax1.second - minmax1.first);
  OREAL d2 = !(minmax2.second - minmax2.first);

  if (d1 > d2)
  {
    int temp = inindex; inindex = outindex; outindex = temp;
  }

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTrianglesByLevel(otree.cells(),0,tris);
    tris.saveSTL(DEBUG_DIR + "octree background cells.stl","Octree",true);
  }
#endif

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(),-1,tris);
    tris.saveSTL(DEBUG_DIR + "octree cells undefined.stl","Octree",true);
  }
#endif

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(),inindex,tris);
    tris.saveSTL(DEBUG_DIR + "octree cells inner.stl","Octree",true);
  }
#endif

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(),outindex,tris);
    tris.saveSTL(DEBUG_DIR + "octree cells outer.stl","Octree",true);
  }
#endif

#ifdef DEBUG_OTRIS
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(otree.cells(),3,tris);
    tris.saveSTL(DEBUG_DIR + "octree cells raster.stl","Octree",true);
  }
#endif
}
