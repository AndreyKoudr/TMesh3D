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
#include "TDelaunay3D.h"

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

// smooth upper layer of inner nodes to make it smoother
#define LAPLACE_SMOOTH OREAL(0.5) //!!!!!!
//#define LAPLACE_SMOOTH OREAL(0.75) //!!!!!!

// impeller R
#define PUMP_R 7.654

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
    atris.saveSTL(DEBUG_DIR + "atris.stl","Octree",true);
  #endif

  // octree
  OOctree otree;
  int inindex = 1; 
  int outindex = 2;

  t1 = high_resolution_clock::now();

  // background cell size
  T cell_size = atris.maxSize() * 0.1;
  makeOctreeFromTriangles<T>(atris,otree,cell_size,REFINE_MAX,inindex,outindex,
    MAX_LEVEL,EXPAND_COEF);

  t2 = high_resolution_clock::now();
  auto time_span1 = duration_cast<duration<double>>(t2 - t1);
  cout << "Octree, time " << time_span1.count() << endl; 

  // smallest cell size
  T smallsize = otree.meanRealCellSize(REFINE_MAX);

  //!!!!!!! remove inner ring
  for (auto &cell : otree.cells())
  {
    IPosition centre = cell.first;
    OVECTOR c = otree.intToRealCoord(centre);

    OREAL r = sqrt(c.X * c.X + c.Y * c.Y);
    if (r < PUMP_R - smallsize * 0.25) //!!!!!! temporary
  //  if (r < PUMP_R - smallsize)
      cell.second.data.first = outindex;
  }

  // refined triangles
  TTriangles<T> rtris;
  atris.refine(smallsize,rtris,PARM_TOLERANCE);

  rtris.buildConnectivityArray(tolerance);

  #ifdef SAVE_DEBUG
    rtris.saveSTL(DEBUG_DIR + "rtris.stl","Octree",true);
  #endif

  // faces made up of 4 corners defines by integer positions in cells
  std::vector<std::array<IPosition,4>> ifaces;
  // ... corresponding cells which have these faces
  std::vector<IPosition> ifacecells;

  cout << "Extracting boundary faces ..." << endl;

  otree.extractBoundaryFaces(otree.cells(),inindex,3,ifaces,ifacecells);

  cout << "Faces to triangles ..." << endl;

  // smooth all faces in ftris triangles on faces
  TTriangles<OREAL> iftris;
  // IPosition coordinates of two triangles per face
  std::vector<IPosition> ifintcoords;

  // extract data
  otree.facesToTriangles(ifaces,iftris,ifintcoords,tolerance);

  cout << "Smoothing faces ..." << endl;

  // smooth
  iftris.smoothLaplace(LAPLACE_SMOOTH);

  #ifdef SAVE_DEBUG
    iftris.saveSTL(DEBUG_DIR + "iftris.stl","Octree",true);
  #endif

  //===== Make tris by Delaunay between rtris and iftris =====

  iftris.buildConnectivityArray(tolerance); //!!!!!!!

//rtris = atris; //!!!!!!!

#if 1
  SurfaceMesh<T> surfA;
  surfA.vertices = rtris.coords;
  for (LINT i = 0; i < rtris.numFaces(); i++)
  {
    Tri<T> tri;
    std::array<int,3> corners = rtris.threeCornerNumbers(i);
    tri.v[0] = corners[0];
    tri.v[1] = corners[1];
    tri.v[2] = corners[2];
    tri.normal = rtris.faceNormal(i);
    surfA.triangles.push_back(tri);
  }

  SurfaceMesh<T> surfB;
  surfB.vertices = iftris.coords;
  for (LINT i = 0; i < iftris.numFaces(); i++)
  {
    Tri<T> tri;
    std::array<int,3> corners = iftris.threeCornerNumbers(i);
    tri.v[0] = corners[0];
    tri.v[1] = corners[1];
    tri.v[2] = corners[2];
    tri.normal = iftris.faceNormal(i);
    surfB.triangles.push_back(tri);
  }

  std::vector<TPoint<T>> points;

  std::vector<Tet<T>> itets = meshLayerBetweenSurfaces<T>(surfA,surfB,
    smallsize * 2.0,points);

#else

  std::vector<BoundaryTri<T>> boundaryTris;

  // first part from rtris
  for (LINT i = 0; i < rtris.numFaces(); i++)
  {
    BoundaryTri<T> bt;
    std::array<int,3> corners = rtris.threeCornerNumbers(i);
    bt.v[0] = corners[0];
    bt.v[1] = corners[1];
    bt.v[2] = corners[2];
    bt.normal = rtris.faceNormal(i);
    boundaryTris.push_back(bt);
  }

  int count = int(rtris.coords.size());

  // second part from iftris
  for (LINT i = 0; i < iftris.numFaces(); i++)
  {
    BoundaryTri<T> bt;
    std::array<int,3> corners = iftris.threeCornerNumbers(i);
    bt.v[0] = count + corners[0];
    bt.v[1] = count + corners[1];
    bt.v[2] = count + corners[2];
    bt.normal = iftris.faceNormal(i);
    boundaryTris.push_back(bt);
  }

  std::vector<OVECTOR> points = rtris.coords; // rtris (refined)
  points.insert(points.end(),iftris.coords.begin(),iftris.coords.end());

  std::vector<Tet> itets;
  ok = TDelaunay3D<OREAL>(points,otree.boxMin,otree.boxMax,itets,tolerance);

  filterExteriorTets<T>(itets,points,boundaryTris);
#endif

  TTriangles<OREAL> tettris;
  for (auto &t : itets)
  {
    tettris.addTri(points[t.v[0]],points[t.v[1]],points[t.v[2]],tolerance);
    tettris.addTri(points[t.v[0]],points[t.v[1]],points[t.v[3]],tolerance);
    tettris.addTri(points[t.v[1]],points[t.v[2]],points[t.v[3]],tolerance);
    tettris.addTri(points[t.v[2]],points[t.v[0]],points[t.v[3]],tolerance);
  }
  tettris.saveSTL(DEBUG_DIR + "tetras.stl","Tetras",true);


  cout << endl << "Press ENTER to exit..." << endl;
  getchar();
}
