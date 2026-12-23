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
#include "Delaunay3D.h"
#include "QEFSolver3D.h"
#include "QEFFastCholesky3D.h"
#include "MeshSDF.h"
#include "DualQuadGenerator.h"
#include "EdgeHermiteExtractor.h"
#include "BoundaryStitcher.h"
#include "ExportVTKBinary.h"
#include "OctreeTransitionMesher.h"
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

// Real value type
#define T OREAL

// save debug info
#define SAVE_DEBUG

#ifdef NDEBUG
  #undef SAVE_DEBUG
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

// threshold parameter for QEF solver which defines smoothness
#define QEF_THRESHOLD 0.3 //!!!!!!!

// Box expansion coefficient
#define EXPAND_COEF 1.1

// Layers
#define NUM_LAYERS 1
#define LAYER_POWER 1.0

// smooth upper layer of inner nodes to make it smoother
#define LAPLACE_SMOOTH T(0.5) 

// impeller R
#define PUMP_R 7.654

/*****************************************************************************/

using namespace tcad;
using namespace std;
using namespace chrono;

int main()
{
  // start hight-res timer
  high_resolution_clock::time_point t1,t2;

  //===== Load geometry =====

  // load geometry STL file (solid) with a volute lid from Volute.stl;
  std::string partname;
  bool binary;
  TTriangles<T> atris;

  T tolerance = 0.0;
  bool ok = atris.loadSTL(VOLUTE_FILENAME,partname,binary,tolerance,T(0.0),T(0.0));
  assert(ok);

  // make normals point inside
  atris.flipNormals();

  #ifdef SAVE_DEBUG
    atris.saveSTL(DEBUG_DIR + "atris.stl","Octree",true);
  #endif

  // background celle size, maxSize() - relates to the whole model
  T cell_size = atris.maxSize() * 0.1; 

  //===== Refine triangles ======

#ifdef REFINE_TRIS

  // refine triangles
  TTriangles<T> rtris;
  atris.refine(cell_size,rtris,PARM_TOLERANCE); 

  rtris.buildConnectivityArray(tolerance);

  rtris.flipNormals(); 
  std::vector<std::pair<LINT,LINT>> badedges;
  bool rok1 = rtris.manifold(tolerance,badedges);
  bool rok2 = rtris.solid(tolerance,badedges);

  cout << "rtris manifold " << rok1 << ", solid " << rok2 << endl;

  #ifdef SAVE_DEBUG
    rtris.saveSTL(DEBUG_DIR + "rtris.stl","Octree",true);
  #endif

  rtris.flipNormals(); 

  atris = rtris;

#endif

  //===== Make octree with cells refined to REFINE_MAX near surfaces ======

  // octree
  OOctree otree;
  int inindex = 1; 
  int outindex = 2;

  // measure only mesh generation time
  t1 = high_resolution_clock::now();

  // background cell size
  makeOctreeFromTriangles<T>(atris,otree,cell_size,REFINE_MAX,inindex,outindex,
    MAX_LEVEL,EXPAND_COEF);

  //===== Mesh generation =====

  // calculate signed distance
  MeshSDF<T> SDF;
  SDF.build(atris,tolerance);

  // extract raster cells
  OCELLS rcells;
  otree.extractCells(3,rcells);

  // extract raster nodes
  ONODES rnodes;
  otree.extractCellNodes(rcells,rnodes);

  // keep corner triangles to generate candidate tris
  std::vector<std::vector<LINT>> cornerTris;
  atris.getCornerTris(cornerTris);

  // this is what we want : a list of triangles for every node of
  // raster cells
  OPOINTS tlist;
  for (auto &c : rcells)
  {
    std::array<IPosition,8> nodes8 = otree.cell8Coordinates(c.first);
    for (auto &n : nodes8)
    {
      std::set<LINT> triNumbers = {c.second.data.second};
      atris.getTriNeighbours(1,cornerTris,triNumbers);
      tlist[n].insert(triNumbers.begin(),triNumbers.end());
    }
  }

  // set signed distance field value in rnodes in node.second.data.W
  // ... also prepare indexed nodes
  std::vector<std::pair<IPosition,ONode<ONODE_DATA>>> irnodes;
  std::map<IPosition,uint32_t,IPosCompare> node_to_idx;
  for (auto &node : rnodes)
  {
    TPoint<T> pos = otree.intToRealCoord(node.first);

    std::vector<uint32_t> candidate_tris;
    for (auto tri : tlist[node.first])
      candidate_tris.push_back(uint32_t(tri));

    assert(candidate_tris.size() > 0);

    // keep signed distance in node data
    node.second.data.W = SDF.signedDistance(pos,candidate_tris);

    // store cell in an indexed vector
    irnodes.push_back({node.first,node.second});
    node_to_idx.insert({node.first,uint32_t(irnodes.size() - 1)});
  }

  // sort out raster cells (test every edge for differnt-sign SDFs)
  // these are same rcells but indexed in std::vector
  std::vector<std::pair<IPosition,OCell<OCELL_DATA>>> ircells;
  // dual contouring points for such cells
  std::vector<TPoint<T>> dqpoints;

  ircells.reserve(rcells.size());
  dqpoints.reserve(rcells.size());

  for (auto &c : rcells)
  {
    std::array<IPosition,8> nodes8 = otree.cell8Coordinates(c.first);
    std::array<TPoint<T>,8> coords8 = otree.cell8RealCoordinates(c.first);

    // if an edge has different signs at ends
    // point + normal
    QEFSolver3D<T> solver;

    bool crosses_surface = false;
    bool allnegative = true;

#if 0 // calculate candidates for every couple of nodes (below)
    std::set<uint32_t> scandidate_tris;
    for (auto e : googleEdges)
    {
        // from both nodes
        for (auto tri : tlist[nodes8[e[0]]])
          scandidate_tris.insert(uint32_t(tri));
        for (auto tri : tlist[nodes8[e[1]]])
          scandidate_tris.insert(uint32_t(tri));
    }
#endif
    for (auto e : googleEdges)
    {
      if (rnodes[nodes8[e[0]]].data.W * rnodes[nodes8[e[1]]].data.W < 0.0)
      {
        // from both nodes
        std::set<uint32_t> scandidate_tris;
        for (auto tri : tlist[nodes8[e[0]]])
          scandidate_tris.insert(uint32_t(tri));
        for (auto tri : tlist[nodes8[e[1]]])
          scandidate_tris.insert(uint32_t(tri));
        std::vector<uint32_t> candidate_tris(scandidate_tris.begin(),scandidate_tris.end());

        // this must be called for sign-changing edges only
        EdgeHermiteExtractor<T>::HermiteSample<T> sample = EdgeHermiteExtractor<T>::extractOnEdge(
          coords8[e[0]],coords8[e[1]],
          rnodes[nodes8[e[0]]].data.W,rnodes[nodes8[e[1]]].data.W,
          atris,candidate_tris);

        solver.addPlane(sample.point,sample.normal); // there is also a fallback here

        crosses_surface = true;
      } else
      {
        if (rnodes[nodes8[e[0]]].data.W > 0.0 || rnodes[nodes8[e[1]]].data.W > 0.0)
          allnegative = false;
      }
    }

    // change type from raster 3 to cut 4, it is changed everywhere, in both
    // rcells and ircells
    if (crosses_surface)
    {
      c.second.data.first = 4;
    } else
    {
      // change type from raster 3 to cut 5 (raster inside), it is changed everywhere, in both
      // rcells and ircells
      if (!allnegative)
        c.second.data.first = 5;
    }

    // store cell in an indexed vector
    ircells.push_back({c.first,c.second});

    // calculate dual quad point and store it
    std::pair<TPoint<T>,TPoint<T>> minmax = otree.minMaxCoordinates(c.first,0.0);
    TPoint<T> point = solver.solve(minmax.first,minmax.second,QEF_THRESHOLD);
    dqpoints.push_back(point);
  }

  // fill octree leaves for dual quad generator
  std::vector<DualQuadGenerator<T>::OctreeLeaf> genleaves;
  std::map<IPosition,uint32_t,IPosCompare> centre_to_idx;

  genleaves.reserve(ircells.size());

  for (int i = 0; i < int(ircells.size()); i++)
  {
    auto &c = ircells[i];

    std::array<IPosition,8> nodes8 = otree.cell8Coordinates(c.first);
    std::pair<TPoint<T>,TPoint<T>> minmax = otree.minMaxCoordinates(c.first,0.0);

    DualQuadGenerator<T>::OctreeLeaf leaf;
    leaf.min_pt = minmax.first;
    leaf.max_pt = minmax.second;
    leaf.level = otree.level(c.first);
    assert(leaf.level == REFINE_MAX);

    for (int j = 0; j < nodes8.size(); j++)
    {
      leaf.corner_sdf[j] = rnodes[nodes8[googleNodes[j]]].data.W;
    }

    leaf.dual_vertex_id = (uint32_t) i;
    leaf.cellpos = c.first;

    centre_to_idx.insert({c.first,i});

    genleaves.push_back(leaf);
  }

#if 1
//!!!!!!! #ifdef SAVE_DEBUG
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(rcells,4,tris);
    tris.saveSTL(DEBUG_DIR + "raster cells 4.stl","Octree",true);
  }
  {
    TTriangles<OREAL> tris;
    otree.cellsToTriangles(rcells,5,tris);
    tris.saveSTL(DEBUG_DIR + "raster cells 5.stl","Octree",true);
  }
#endif

  // generator generates dual quads
  std::vector<DualQuadGenerator<T>::DualQuad> quads = DualQuadGenerator<T>::generate(genleaves,
    otree,REFINE_MAX,centre_to_idx);

  #if 1
  //!!!!!!! #ifdef SAVE_DEBUG
    TTriangles<T> qtris;
    for (auto q : quads)
    {
      if (q.is_triangle)
      {
        qtris.addTri(dqpoints[q.v[0]],dqpoints[q.v[1]],dqpoints[q.v[2]],0.0);
      } else
      {
        TPoint<T> c[4] = {dqpoints[q.v[0]],dqpoints[q.v[1]],dqpoints[q.v[2]],dqpoints[q.v[3]]};
        T d0 = !(c[2] - c[0]);
        T d1 = !(c[3] - c[1]);
        if (d0 < d1)
        {
          qtris.addTri(c[0],c[1],c[2],0.0);
          qtris.addTri(c[2],c[3],c[0],0.0);
        } else
        {
          qtris.addTri(c[0],c[1],c[3],0.0);
          qtris.addTri(c[1],c[2],c[3],0.0);
        }
      }
    }

    // to make it look like solid
    qtris.flipNormals();

    bool qok1 = qtris.manifold(tolerance,badedges);
    bool qok2 = qtris.solid(tolerance,badedges);

    cout << "qtris manifold " << qok1 << ", solid " << qok2 << endl;

    qtris.saveSTL(DEBUG_DIR + "qtris.stl","Octree",true);
  #endif

  // stitch dual quads with inner raster cells
  std::vector<BoundaryStitcher<T>::StitchedLeaf> stleaves;
  stleaves.reserve(ircells.size());

  for (int i = 0; i < int(ircells.size()); i++)
  {
    auto &c = ircells[i];

    std::array<IPosition,8> nodes8 = otree.cell8Coordinates(c.first);
    std::pair<TPoint<T>,TPoint<T>> minmax = otree.minMaxCoordinates(c.first,0.0);

    BoundaryStitcher<T>::StitchedLeaf leaf;

    leaf.min_pt = minmax.first;
    leaf.max_pt = minmax.second;
    leaf.level = otree.level(c.first);
    assert(leaf.level == REFINE_MAX);

    for (int j = 0; j < nodes8.size(); j++)
    {
      leaf.corner_sdf[j] = rnodes[nodes8[googleNodes[j]]].data.W;
      leaf.corner_ids[j] = node_to_idx[nodes8[googleNodes[j]]];
    }

    leaf.qef_vertex_id = (c.second.data.first == 4) ? (uint32_t(irnodes.size()) + uint32_t(i)) : UINT32_MAX;

    leaf.fluid_anchor_id = -1;

    stleaves.push_back(leaf);
  }

  // vertices contain : irnodes + dqpoints + anchors added by buildFluidAnchors()
  // node_to_idx contains numeration for irnodes
  std::vector<TPoint<T>> global_verts;

  global_verts.reserve(irnodes.size() * 3);
  for (auto n : irnodes)
  {
    TPoint<T> coord = otree.intToRealCoord(n.first);
    global_verts.push_back(coord);
  }

  // add dq points (unindexed)
  global_verts.insert(global_verts.end(),dqpoints.begin(),dqpoints.end());

  // add anchors (unindexed)
  BoundaryStitcher<T>::buildFluidAnchors(stleaves,global_verts);

  std::vector<VolumeCell> out_cells;
  BoundaryStitcher<T>::stitchBoundaryLayer(stleaves,otree,REFINE_MAX,centre_to_idx,out_cells);


#if 1 //!!!!!!!
  {
    exportVTKBinary(DEBUG_DIR + "boundary.vtk",global_verts,out_cells);

    TTriangles<T> tris;
    meshToTriangles<T>(global_verts,out_cells,tris);
    tris.saveSTL(DEBUG_DIR + "boundary.stl","Octree",true);
  }
#endif

  cout << "Octree : num cells " << otree.numCells() << 
    ", num nodes " << otree.numNodes() << ", background cell size " << cell_size << endl;

  // all octree nodes must be in global_verts
  for (auto &node : otree.nodes())
  {
    // take nodes those which are not in global_verts
    if (node_to_idx.find(node.first) == node_to_idx.end())
    {
      TPoint<T> pos = otree.intToRealCoord(node.first);
      global_verts.push_back(pos);
      node_to_idx.insert({node.first,uint32_t(global_verts.size() - 1)});
    }
  }

  // apply transition mesher to cells of type 5 (raster inner)
  for (auto &c : ircells)
  {
    if (otree.isLeaf(c.first) && c.second.data.first == 5)
    {
      // allocate middle point
      TPoint<T> coord = otree.intToRealCoord(c.first);
      global_verts.push_back(coord);
      node_to_idx.insert({c.first,uint32_t(global_verts.size()) - 1});

      OctreeTransitionMesher<T>::CoarseCellTopology leaf;

      IPosition cell_corners[27];
      otree.getConformingCoordinates(c.first,cell_corners);

      // basic 8 corners
      for (int i = 0; i < 8; i++)
      {
        uint32_t index = node_to_idx[cell_corners[google_corners[i]]];
        assert(index >= 0);
        leaf.corners[i] = index;
      }

      // just allocated centre
      leaf.center = uint32_t(global_verts.size()) - 1;

      // hanging/not hanging nodes at the middle of edges
      for (int i = 0; i < 12; i++)
      {
        if (otree.nodeExists(cell_corners[google_edge_mid[i]]))
        {
          uint32_t index = node_to_idx[cell_corners[google_edge_mid[i]]];
          assert(index >= 0);
          leaf.edge_mid[i] = index;
        } else
        {
          leaf.edge_mid[i] = UINT32_MAX;
        }
      }

      // hanging/not hanging nodes at the middle of faces
      for (int i = 0; i < 6; i++)
      {
        if (otree.nodeExists(cell_corners[google_face_mid[i]]))
        {
          uint32_t index = node_to_idx[cell_corners[google_face_mid[i]]];
          assert(index >= 0);
          leaf.face_mid[i] = index;
        } else
        {
          leaf.face_mid[i] = UINT32_MAX;
        }
      }

      OctreeTransitionMesher<T>::decomposeCoarseCell(leaf,out_cells);
    }
  }

#if 1 //!!!!!!!
  {
    exportVTKBinary(DEBUG_DIR + "boundary 2.vtk",global_verts,out_cells);

    TTriangles<T> tris;
    meshToTriangles<T>(global_verts,out_cells,tris);
    tris.saveSTL(DEBUG_DIR + "boundary 2.stl","Octree",true);
  }
#endif

  // apply transition mesher to all inner cells
  for (auto &c : otree.cells())
  {
    if (otree.isLeaf(c.first) && c.second.data.first == inindex)
    {
      // allocate middle point
      TPoint<T> coord = otree.intToRealCoord(c.first);
      global_verts.push_back(coord);
      node_to_idx.insert({c.first,uint32_t(global_verts.size()) - 1});

      OctreeTransitionMesher<T>::CoarseCellTopology leaf;

      IPosition cell_corners[27];
      otree.getConformingCoordinates(c.first,cell_corners);

      // basic 8 corners
      for (int i = 0; i < 8; i++)
      {
        uint32_t index = node_to_idx[cell_corners[google_corners[i]]];
        assert(index >= 0);
        leaf.corners[i] = index;
      }

      // just allocated centre
      leaf.center = uint32_t(global_verts.size()) - 1;

      // hanging/not hanging nodes at the middle of edges
      for (int i = 0; i < 12; i++)
      {
        if (otree.nodeExists(cell_corners[google_edge_mid[i]]))
        {
          uint32_t index = node_to_idx[cell_corners[google_edge_mid[i]]];
          assert(index >= 0);
          leaf.edge_mid[i] = index;
        } else
        {
          leaf.edge_mid[i] = UINT32_MAX;
        }
      }

      // hanging/not hanging nodes at the middle of faces
      for (int i = 0; i < 6; i++)
      {
        if (otree.nodeExists(cell_corners[google_face_mid[i]]))
        {
          uint32_t index = node_to_idx[cell_corners[google_face_mid[i]]];
          assert(index >= 0);
          leaf.face_mid[i] = index;
        } else
        {
          leaf.face_mid[i] = UINT32_MAX;
        }
      }

      OctreeTransitionMesher<T>::decomposeCoarseCell(leaf,out_cells);
    }
  }

//for (int i = 0; i < int(global_verts.size()); i++)
//{
//  T len = !(global_verts[i]);
//  if (len < 0.001)
//  {
//    int hshshs = 0;
//  }
//}

#if 1 //!!!!!!!
  {
    exportVTKBinary(DEBUG_DIR + "boundary 3.vtk",global_verts,out_cells);

    TTriangles<T> tris;
    meshToTriangles<T>(global_verts,out_cells,tris);
    tris.saveSTL(DEBUG_DIR + "boundary 3.stl","Octree",true);
  }
#endif


  t2 = high_resolution_clock::now();
  auto time_span1 = duration_cast<duration<double>>(t2 - t1);
  cout << "Octree, time " << time_span1.count() << endl; 


























  //===== Body-fitting =====

  // outer faces of inner cells made up of 4 corners defined by integer positions in cells
  std::vector<std::array<IPosition,4>> ifaces;
  // ... corresponding cells which have these faces
  std::vector<IPosition> ifacecells;

  cout << "Extracting boundary faces ..." << endl;

  otree.extractBoundaryFaces(otree.cells(),inindex,3,ifaces,ifacecells);

  cout << "Faces to triangles ..." << endl;

  // smooth all faces in ftris triangles on faces
  TTriangles<T> iftris;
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
  THexes<T> innermesh;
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
  THexes<T> bfmesh;       // as hexes
  TTriangles<T> ttris;    // as tetras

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
    T mindist = std::numeric_limits<T>::max();
    TPoint<T> ray_intr;
    bool found = false;

#if 1
    for (int i = 0; i < int(atris.numFaces()); i++)
    {
      TPoint<T> intersection;
      std::array<TPoint<T>,3> triangle = atris.threeCorners(i);
#if 1
      //int dummy;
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

    std::array<TPoint<T>,8> nodes = {
      lcorner[0],
      lcorner[1],
      lcorner[2],
      lcorner[3],
      ucorner[0],
      ucorner[1],
      ucorner[2],
      ucorner[3]
    };

    std::array<TPoint<T>,4> dnodes = {
      (ucorner[0] - lcorner[0]),
      (ucorner[1] - lcorner[1]),
      (ucorner[2] - lcorner[2]),
      (ucorner[3] - lcorner[3])
    };

    for (int l = 0; l < NUM_LAYERS; l++)
    {
      T U0 = T(l) / T(NUM_LAYERS);
      T U1 = T(l + 1) / T(NUM_LAYERS);

      U0 = pow(U0,LAYER_POWER);
      U1 = pow(U1,LAYER_POWER);

      std::array<TPoint<T>,8> layernodes = {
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


#if 1
  {
    //===== 3D Delaunay =====
    delaunay::BowyerWatson3D delaunay;
    std::vector<OVECTOR> inputVertices;
    size_t tetraCount = 0,verticesCount = 0,facesCount = 0;
	  std::vector<OVECTOR> vertices;
    std::vector<int> faces;

    for (auto h : hex_edges)
    {
      inputVertices.push_back(h.second[0]);
      inputVertices.push_back(h.second[1]);
    }

  //  std::array<OVECTOR,8> nodes = mesh.hexNodes(i);

  //  for (auto n : nodes)
  //  {
  //    inputVertices.push_back(n);
  //  }

    bool ok5 = delaunay.invoke(inputVertices,tolerance,tetraCount,verticesCount,facesCount,vertices,faces);

    //!!!!!!
    cout << 
      std::string(" tetraCount ") + std::to_string(tetraCount) +
      std::string(" verticesCount ") + std::to_string(verticesCount) +
      std::string(" facesCount ") + std::to_string(facesCount) +
      std::string(" ok ") + std::to_string(int(ok)) << endl;

    TTriangles<T> ttris;
    // convert vertices into triangles
    {
      for (int i = 0; i < facesCount * 3; i += 3)
      {
        ttris.addTri(vertices[faces[i]],vertices[faces[i + 1]],vertices[faces[i + 2]],tolerance);
      }
    }

    ttris.saveSTL(DEBUG_DIR + "Body fitting mesh 11.stl","Octree",true);
  }

#endif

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

    TPoint<T> ucorner;
    T mindist = std::numeric_limits<T>::max();
    for (auto n : numbers)
    {
      int dummy;
      OVECTOR closest = atris.closestPoint(n,fcorner.second.first,dummy); 
      T dist = !(fcorner.second.first - closest);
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
    T mindist = std::numeric_limits<T>::max();
    for (auto t : numbers)
    {
      T dist = !(fcorner.second.first - atris.faceCentre(t));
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

  THexes<T> bfmesh2;       // as hexes

  // purpose is to make hexes from inner smoothed face to the real surface
  for (int i = 0; i < ifaces.size(); i++)
  {
    OVECTOR lcorner[4], ucorner[4];

    for (int k = 0; k < 4; k++)
    {
      lcorner[k] = fcornertris[ifaces[i][k]].first;
      ucorner[k] = surfacepoint[ifaces[i][k]];
    }

    std::array<TPoint<T>,8> nodes = {
      lcorner[0],
      lcorner[1],
      lcorner[2],
      lcorner[3],
      ucorner[0],
      ucorner[1],
      ucorner[2],
      ucorner[3]
    };

    std::array<TPoint<T>,4> dnodes = {
      (ucorner[0] - lcorner[0]),
      (ucorner[1] - lcorner[1]),
      (ucorner[2] - lcorner[2]),
      (ucorner[3] - lcorner[3])
    };

    for (int l = 0; l < NUM_LAYERS; l++)
    {
      T U0 = T(l) / T(NUM_LAYERS);
      T U1 = T(l + 1) / T(NUM_LAYERS);

      U0 = pow(U0,LAYER_POWER);
      U1 = pow(U1,LAYER_POWER);

      std::array<TPoint<T>,8> layernodes = {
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
  ok = TDelaunay3D<T>(points,otree.boxMin,otree.boxMax,itets,tolerance);

  filterExteriorTets<T>(itets,points,boundaryTris);

  TTriangles<T> tettris;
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
