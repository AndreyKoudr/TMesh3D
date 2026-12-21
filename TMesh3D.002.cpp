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
#include "THexes.h"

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
#define REFINE_MAX 4 //!!!!!!!!

// octree max level
#define MAX_LEVEL 8

// refine triangles?
#define REFINE_TRIS

// Box expansion coefficient
#define EXPAND_COEF 1.1

// Layers
#define NUM_LAYERS 1
#define LAYER_POWER 1.0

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

  // maxSize() - relates to whole model
  T cell_size = atris.maxSize() * 0.1;

#ifdef REFINE_TRIS

  // smallest cell size
//  T smallsize = otree.meanRealCellSize(REFINE_MAX);

  // refine triangles
  TTriangles<T> rtris;
  atris.refine(cell_size,rtris,PARM_TOLERANCE);
//  atris.refine(smallsize,rtris,PARM_TOLERANCE);

  rtris.buildConnectivityArray(tolerance);

  #ifdef SAVE_DEBUG
    rtris.saveSTL(DEBUG_DIR + "rtris.stl","Octree",true);
  #endif

  atris = rtris;

#endif

  // octree
  OOctree otree;
  int inindex = 1; 
  int outindex = 2;

  t1 = high_resolution_clock::now();

  // background cell size
  makeOctreeFromTriangles<T>(atris,otree,cell_size,REFINE_MAX,inindex,outindex,
    MAX_LEVEL,EXPAND_COEF);

  t2 = high_resolution_clock::now();
  auto time_span1 = duration_cast<duration<double>>(t2 - t1);
  cout << "Octree, time " << time_span1.count() << endl; 

  ////!!!!!!! remove inner ring
  //for (auto &cell : otree.cells())
  //{
  //  IPosition centre = cell.first;
  //  OVECTOR c = otree.intToRealCoord(centre);

  //  OREAL r = sqrt(c.X * c.X + c.Y * c.Y);
  //  if (r < PUMP_R - smallsize * 0.25) //!!!!!! temporary
  ////  if (r < PUMP_R - smallsize)
  //    cell.second.data.first = outindex;
  //}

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

  // calculate normals at nodes (averaging among triangles at nodes)
  std::vector<TPoint<T>> ifnormals;
  iftris.getCornerNormals(ifnormals);

  // Modify inner mesh after smoothing : change coordinates mentioned in faces (ftris)

  // fnodes : IPosition -> triangle node number
#ifdef USE_HASH
  std::unordered_map<IPosition,LINT,IPosHash> fnodes;
#else
  std::map<IPosition,LINT,IPosCompare> fnodes;
#endif

  for (LINT i = 0; i < static_cast<LINT>(ifintcoords.size()); i++)
  {
    fnodes.insert(std::pair<IPosition,LINT>(ifintcoords[i],i));
  }

  // smooth inner mesh by copying coordinates from iftris (already smoothed)
  // mesh is actually triangles; every 12 triangles make a hex; create inner mesh of cells
  THexes<OREAL> innermesh;
  std::vector<IPosition> imeshcellcoords;
  std::vector<IPosition> imeshtricoords;
  otree.cellsToTriangles(otree.cells(),inindex,innermesh,imeshcellcoords,imeshtricoords,tolerance);

  innermesh.saveSTL(DEBUG_DIR + "Inner mesh unsmoothed.stl","Octree",true);

  // modify inner mesh
  for (size_t i = 0; i < innermesh.coords.size(); i++)
  {
    auto c = fnodes.find(imeshtricoords[i]);
    if (c != fnodes.end())
    {
      innermesh.coords[i] = iftris.coords[c->second];
    }
  }

  innermesh.saveSTL(DEBUG_DIR + "Inner mesh smoothed.stl","Octree",true);


#ifdef CHECK_MESH
  bool ok0 = checkHexes(innermesh,"inner mesh",false,tolerance);
#endif

  LINT innermeshsize = innermesh.numHexes();

  cout << "Making layers ..." << endl;

  // make hex mesh from inner mesh to actual surface
  THexes<OREAL> bfmesh;       // as hexes
  TTriangles<OREAL> ttris;    // as tetras

  // to count errors in findMinDistance()
  int count = 0;

  // approximate "boundary layer" thickness
  T raster_thickness = otree.meanRealCellSize(REFINE_MAX);
  T layer_thickness = raster_thickness * 0.5;

  // purpose is to make hexes from inner smoothed face to the real surface

  // distribute atris over background cells
  std::vector<std::vector<LINT>> cell_tris;
  atris.fillCells(otree,cell_tris);

  // cast rays along normals from all iftris points till intersections
  // with atris : two points from inner mesh to surface triangle
#ifdef USE_HASH
  std::unordered_map<IPosition,std::array<OVECTOR,2>,IPosHash> hex_edges; 
#else
  std::map<IPosition,std::array<OVECTOR,2>,IPosCompare> hex_edges;
#endif

  #ifdef SAVE_DEBUG
    atris.saveSTL(DEBUG_DIR + "atris before.stl","Octree",true);
  #endif

  for (auto node : fnodes)
  {
    // integer coordinate
    IPosition pos = node.first;

    // iftris triangle node
    auto trinode = node.second;
    OVECTOR lower = iftris.coords[trinode];

    // now we need upper points as intersection with atris surface
    TPoint<T> normal = ifnormals[trinode];

    // cast ray
    TPoint<T> ray_start = lower;
    TPoint<T> ray_end = ray_start + normal * raster_thickness * 20.0; //!!!!!!! just in case make it thicker

    // make box for ray min/max
    TPoint<T> min = pointMin<T>(ray_start,ray_end);
    TPoint<T> max = pointMax<T>(ray_start,ray_end);

    std::array<TPoint<T>,8> box;
    makeBox<T>(min,max,box);

    // non-empty cell numbers to contain the ray
    std::set<LINT> cell_numbers;
    for (int j = 0; j < 8; j++)
    {
      LINT index = otree.findCell(box[j]);
      assert(index >= 0);

      cell_numbers.insert(index);
    }

    // now try intersect the ray with triangles in cell_numbers
    OREAL mindist = std::numeric_limits<OREAL>::max();
    TPoint<T> ray_intr;
    bool found = false;

#if 1
    for (int i = 0; i < int(atris.numFaces()); i++)
    {
      TPoint<T> intersection;
      std::array<TPoint<T>,3> triangle = atris.threeCorners(i);
#if 1
      int dummy;
      //intersection = atris.closestPoint(i,ray_start,dummy); 
      intersection = tcad::closestPointOnTriangle<T>(ray_start,triangle[0],triangle[1],triangle[2]); 

      T dist = !(intersection - ray_start);
      if (dist < mindist)
      {
        mindist = dist;
        ray_intr = intersection;
        found = true;
      }
#else
      T U;
      bool backfaced = false; 
      if (segTriIntersectMT<T>(ray_start,ray_end,triangle,U,intersection,PARM_TOLERANCE,&backfaced))
      {
        if (!backfaced) //!!!!!!!
        {
          T dist = !(intersection - ray_start);
          if (dist < mindist)
          {
            mindist = dist;
            ray_intr = intersection;
            found = true;
          }
        }
      }
#endif
    }
#else
    for (auto index : cell_numbers)
    {
      for (auto tri_number : cell_tris[index])
      {
        T U;
        TPoint<T> intersection;
        bool backfaced = false; 
        std::array<TPoint<T>,3> triangle = atris.threeCorners(tri_number);
        if (segTriIntersectMT<T>(ray_start,ray_end,triangle,U,intersection,PARM_TOLERANCE,&backfaced))
        {
          if (!backfaced) //!!!!!!!
          {
            T dist = !(intersection - ray_start);
            if (dist < mindist)
            {
              mindist = dist;
              ray_intr = intersection;
              found = true;
            }
          }
        }
      }
    }
#endif

//!!!!!!!!!!!!!!!!!!!!!!!!

//    if (!found)
//      ray_intr = ray_start + normal * raster_thickness;

    assert(found);

    hex_edges.insert({pos,{ray_start,ray_intr}});
  }

  // purpose is to make hexes from inner smoothed face to the real surface
  for (int i = 0; i < ifaces.size(); i++)
  {
    OVECTOR lcorner[4], ucorner[4];

    for (int k = 0; k < 4; k++)
    {
      lcorner[k] = hex_edges[ifaces[i][k]][0];
      ucorner[k] = hex_edges[ifaces[i][k]][1];
    }

    std::array<TPoint<OREAL>,8> nodes = {
      lcorner[0],
      lcorner[1],
      lcorner[2],
      lcorner[3],
      ucorner[0],
      ucorner[1],
      ucorner[2],
      ucorner[3]
    };

    std::array<TPoint<OREAL>,4> dnodes = {
      (ucorner[0] - lcorner[0]),
      (ucorner[1] - lcorner[1]),
      (ucorner[2] - lcorner[2]),
      (ucorner[3] - lcorner[3])
    };

    for (int l = 0; l < NUM_LAYERS; l++)
    {
      OREAL U0 = OREAL(l) / OREAL(NUM_LAYERS);
      OREAL U1 = OREAL(l + 1) / OREAL(NUM_LAYERS);

      U0 = pow(U0,LAYER_POWER);
      U1 = pow(U1,LAYER_POWER);

      std::array<TPoint<OREAL>,8> layernodes = {
        lcorner[0] + dnodes[0] * U0,
        lcorner[1] + dnodes[1] * U0,
        lcorner[2] + dnodes[2] * U0,
        lcorner[3] + dnodes[3] * U0,

        lcorner[0] + dnodes[0] * U1,
        lcorner[1] + dnodes[1] * U1,
        lcorner[2] + dnodes[2] * U1,
        lcorner[3] + dnodes[3] * U1,
      };

      bfmesh.addHex(layernodes,0.0);
    }
  } // loop over faces

  bfmesh.saveSTL(DEBUG_DIR + "Body fitting mesh 1.stl","Octree",true);


  // face corners which contain 
  // (1) lower corner position in real coordinates
  // (2) list of closest triangles from neighbour cells
#ifdef USE_HASH
  std::unordered_map<IPosition,std::pair<OVECTOR,std::set<LINT>>,IPosHash> fcornertris; //!!!!!!! remove tri list
#else
  std::map<IPosition,std::pair<OVECTOR,std::set<LINT>>,IPosCompare> fcornertris;
#endif

  for (int i = 0; i < ifaces.size(); i++)
  {
    // this is cell
    IPosition cpos = ifacecells[i];
    OCELLS::iterator c = otree.cells().find(cpos);

    // every unique corner will contain sum of tris from closest faces
    for (int k = 0; k < 4; k++)
    {
      // face corner position
      IPosition corner = ifaces[i][k];

      // take lower coordinate from face triangles
      OVECTOR lcorner = otree.intToRealCoord(corner); // just in case from unsmoothed octree
      // take lower corner from smoothed triangles
      auto tc = fnodes.find(corner);
      if (tc != fnodes.end())
      {
        lcorner = iftris.coords[tc->second];
      }

      // create list of lcorner+tris for each IPosition face corner
      auto fcorner = fcornertris.find(corner);

      // fill these corners with tri numbers from face cells
      if (fcorner == fcornertris.end())
      {
        fcornertris.insert(std::pair<IPosition,std::pair<OVECTOR,std::set<LINT>>>(corner,
          std::pair<OVECTOR,std::set<LINT>>(lcorner,std::set<LINT>({c->second.data.second}))));
      } else
      {
        fcorner->second.second.insert(c->second.data.second);
      }
    }
  }

  // now find a closest point on tri surface for every face corner
#ifdef USE_HASH
  std::unordered_map<IPosition,OVECTOR,IPosHash> surfacepoint;
#else
  std::map<IPosition,OVECTOR,IPosCompare> surfacepoint;
#endif

  for (auto &fcorner : fcornertris)
  {
    // tri numbers from cells closest to face corners
    std::set<LINT> numbers = fcorner.second.second;
    assert(numbers.size() > 0);

    TPoint<OREAL> ucorner;
    OREAL mindist = std::numeric_limits<OREAL>::max();
    for (auto n : numbers)
    {
      int dummy;
      OVECTOR closest = atris.closestPoint(n,fcorner.second.first,dummy); 
      OREAL dist = !(fcorner.second.first - closest);
      if (dist < mindist)
      {
        mindist = dist;
        ucorner = closest;
      }
    }

#if 1
#else
    // numbers1 to contain single triangle closest by distances between face 
    // corner to the trangles in numbers
    std::set<LINT> numbers1;
    // find single closest tri from numbers
    int index = -1;
    OREAL mindist = std::numeric_limits<OREAL>::max();
    for (auto t : numbers)
    {
      OREAL dist = !(fcorner.second.first - atris.faceCentre(t));
      if (dist < mindist)
      {
        mindist = dist;
        index = t;
      }
    }
    numbers1.insert(index);

    // num tri layers around
    int numlayers = 4; //!!!!!!

    // extend tri list around central tri by numlayers of triangles
    std::set<LINT> numbers0 = numbers1;
    atris.getTriNeighbours(numlayers,cornerTris,numbers0); 

    bool ok = true;
    LINT minnumber = 0;
    // ucorner is the upper corner on original surface
    OVECTOR ucorner = findMinDistance(fcorner.second.first,atris,numbers0,minnumber,ok,count);
#endif

    surfacepoint[fcorner.first] = ucorner;

  } // loop over all face corners

  THexes<OREAL> bfmesh2;       // as hexes

  // purpose is to make hexes from inner smoothed face to the real surface
  for (int i = 0; i < ifaces.size(); i++)
  {
    OVECTOR lcorner[4], ucorner[4];

    for (int k = 0; k < 4; k++)
    {
      lcorner[k] = fcornertris[ifaces[i][k]].first;
      ucorner[k] = surfacepoint[ifaces[i][k]];
    }

    std::array<TPoint<OREAL>,8> nodes = {
      lcorner[0],
      lcorner[1],
      lcorner[2],
      lcorner[3],
      ucorner[0],
      ucorner[1],
      ucorner[2],
      ucorner[3]
    };

    std::array<TPoint<OREAL>,4> dnodes = {
      (ucorner[0] - lcorner[0]),
      (ucorner[1] - lcorner[1]),
      (ucorner[2] - lcorner[2]),
      (ucorner[3] - lcorner[3])
    };

    for (int l = 0; l < NUM_LAYERS; l++)
    {
      OREAL U0 = OREAL(l) / OREAL(NUM_LAYERS);
      OREAL U1 = OREAL(l + 1) / OREAL(NUM_LAYERS);

      U0 = pow(U0,LAYER_POWER);
      U1 = pow(U1,LAYER_POWER);

      std::array<TPoint<OREAL>,8> layernodes = {
        lcorner[0] + dnodes[0] * U0,
        lcorner[1] + dnodes[1] * U0,
        lcorner[2] + dnodes[2] * U0,
        lcorner[3] + dnodes[3] * U0,

        lcorner[0] + dnodes[0] * U1,
        lcorner[1] + dnodes[1] * U1,
        lcorner[2] + dnodes[2] * U1,
        lcorner[3] + dnodes[3] * U1,
      };

      bfmesh2.addHex(layernodes,0.0);
    }
  } // loop over faces

  t2 = high_resolution_clock::now();
  time_span1 = duration_cast<duration<double>>(t2 - t1);
  cout << "body fitting, time " << time_span1.count() << endl; 

  //===== Mesh checks ==========================================================

  bfmesh2.saveSTL(DEBUG_DIR + "Body fitting mesh 2.stl","Octree",true);

#ifdef CHECK_MESH
  bool ok1 = checkHexes(bfmesh,"layer mesh",false,tolerance);
#endif

  LINT bfmeshsize = bfmesh.numHexes();
  //bfmesh.clear();

  cout << "Layer mesh contains " << bfmeshsize << " hexes" << endl;

  cout << "All in all " << innermeshsize + bfmeshsize << " hexes" << endl;

  t2 = high_resolution_clock::now();
  time_span1 = duration_cast<duration<double>>(t2 - t1);
  cout << "time spent " << time_span1.count() << endl; 


#if 1
  SurfaceMesh<T> surfA;
  surfA.vertices = atris.coords;
  for (LINT i = 0; i < atris.numFaces(); i++)
  {
    Tri<T> tri;
    std::array<int,3> corners = atris.threeCornerNumbers(i);
    tri.v[0] = corners[0];
    tri.v[1] = corners[1];
    tri.v[2] = corners[2];
    tri.normal = atris.faceNormal(i);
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

//  std::vector<Tet<T>> itets = meshLayerBetweenSurfaces<T>(surfA,surfB,
//    smallsize * 2.0,points);

#else

  std::vector<BoundaryTri<T>> boundaryTris;

  // first part from atris
  for (LINT i = 0; i < atris.numFaces(); i++)
  {
    BoundaryTri<T> bt;
    std::array<int,3> corners = atris.threeCornerNumbers(i);
    bt.v[0] = corners[0];
    bt.v[1] = corners[1];
    bt.v[2] = corners[2];
    bt.normal = atris.faceNormal(i);
    boundaryTris.push_back(bt);
  }

  int count = int(atris.coords.size());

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

  std::vector<OVECTOR> points = atris.coords; // atris (refined)
  points.insert(points.end(),iftris.coords.begin(),iftris.coords.end());

  std::vector<Tet> itets;
  ok = TDelaunay3D<OREAL>(points,otree.boxMin,otree.boxMax,itets,tolerance);

  filterExteriorTets<T>(itets,points,boundaryTris);

  TTriangles<OREAL> tettris;
  for (auto &t : itets)
  {
    tettris.addTri(points[t.v[0]],points[t.v[1]],points[t.v[2]],tolerance);
    tettris.addTri(points[t.v[0]],points[t.v[1]],points[t.v[3]],tolerance);
    tettris.addTri(points[t.v[1]],points[t.v[2]],points[t.v[3]],tolerance);
    tettris.addTri(points[t.v[2]],points[t.v[0]],points[t.v[3]],tolerance);
  }
  tettris.saveSTL(DEBUG_DIR + "tetras.stl","Tetras",true);

#endif


  cout << endl << "Press ENTER to exit..." << endl;
  getchar();
}
