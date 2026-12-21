/*
MIT License

Copyright (c) 2018 Jan Brýda

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/


#include "Delaunay3DCommon.h"
#include "Delaunay3D.h"
#include "TCAD.h"

using std::vector;

#define UNUSED(x) 

namespace delaunay {

	// =============================================================================
	// DECLARATIONS
	// =============================================================================

	enum class KnownVertices : size_t {
		BBOX_LBF = 0,		///< Bounding box left-bottom-front vertex.
		BBOX_RBF,				///< Bounding box right-bottom-front vertex.
		BBOX_RTF,				///< Bounding box right-top-front vertex.
		BBOX_LTF,				///< Bounding box left-top-front vertex.
		BBOX_LBB,				///< Bounding box left-bottom-back vertex.
		BBOX_RBB,				///< Bounding box right-bottom-back vertex.
		BBOX_RTB,				///< Bounding box right-top-back vertex.
		BBOX_LTB,				///< Bounding box left-top-back vertex.
		COUNT						///< Signalizes how many known vertices there are.
	};

	// =============================================================================
	// IMPLEMENTATION
	// =============================================================================

	// OVERLOADED OPERATORS
	// ====================

	// Following operators on Triangle struct are needed so that a collection of triangles can 
	// be sorted, checked for repeating triangles etc.

	inline bool operator==(const BowyerWatson3D::Triangle & lhs, const BowyerWatson3D::Triangle & rhs) {
		return (lhs.m_v0 == rhs.m_v0) && (lhs.m_v1 == rhs.m_v1) && (lhs.m_v2 == rhs.m_v2);
	}

	inline bool operator!=(const BowyerWatson3D::Triangle & lhs, const BowyerWatson3D::Triangle & rhs) {
		return !(lhs == rhs);
	}

	inline bool operator<(const BowyerWatson3D::Triangle & lhs, const BowyerWatson3D::Triangle & rhs) {
		if (lhs.m_v0 < rhs.m_v0)
			return true;

		if (lhs.m_v0 == rhs.m_v0) {
			if (lhs.m_v1 < rhs.m_v1) {
				return true;
			}
			else if (lhs.m_v1 == rhs.m_v1) {
				return (lhs.m_v2 < rhs.m_v2);
			}
			else {
				return false;
			}
		}
		else
			return false;
	}


	// BOWYER WATSON TRIANGLE IMPLEMENTATION
	// =====================================

	BowyerWatson3D::Triangle::Triangle(BowyerWatson3D & UNUSED(ctx), size_t v0, size_t v1, size_t v2)
	{
		std::array<size_t, 3> indices;
		indices[0] = v0;
		indices[1] = v1;
		indices[2] = v2;

		std::sort(indices.begin(), indices.end());
		
		m_v0 = indices[0];
		m_v1 = indices[1];
		m_v2 = indices[2];
	}

	BowyerWatson3D::Tetrahedron BowyerWatson3D::Triangle::formTetrahedron(BowyerWatson3D & ctx, size_t vertex, OREAL tolerance)
	{
		return Tetrahedron(ctx,m_v0,m_v1,m_v2,vertex,tolerance);
	}


	// BOWYER WATSON TETRAHEDRON IMPLEMENTATION
	// ========================================

	BowyerWatson3D::Tetrahedron::Tetrahedron(BowyerWatson3D & ctx, size_t v0, size_t v1, size_t v2, size_t v3, OREAL tolerance)
		: m_v0(v0), m_v1(v1), m_v2(v2), m_v3(v3)
	{
		const OVECTOR vec0 = ctx.m_vertices[v0];
		const OVECTOR vec1 = ctx.m_vertices[v1];
		const OVECTOR vec2 = ctx.m_vertices[v2];
		const OVECTOR vec3 = ctx.m_vertices[v3];

		// The logic behind this is the same as in 2D version. More info can be found in 
		// BowyerWatson2D::Triangle::Triangle() in "Delaunay2D.cpp".

#if 1
		OVECTOR row0 = (vec0 - vec1) * 2.0;
		OVECTOR row1 = (vec0 - vec2) * 2.0;
		OVECTOR row2 = (vec0 - vec3) * 2.0;
		std::array<OREAL,9> A = {	
			row0.X,row0.Y,row0.Z,
			row1.X,row1.Y,row1.Z,
			row2.X,row2.Y,row2.Z
		};

		OVECTOR rhs(
			squareSum(vec0) - squareSum(vec1),
			squareSum(vec0) - squareSum(vec2),
			squareSum(vec0) - squareSum(vec3));

		bool ok = solveSystemWithPivoting<OREAL>(3,&A[0],&rhs.X,TOLERANCE(OREAL));

		//m_isBad = !ok;

#else
		Matrix3d matrix;
		matrix.row(0) = 2.0 * (vec0 - vec1);
		matrix.row(1) = 2.0 * (vec0 - vec2);
		matrix.row(2) = 2.0 * (vec0 - vec3);

		OVECTOR rhs;
		rhs(0) = squareSum(vec0) - squareSum(vec1);
		rhs(1) = squareSum(vec0) - squareSum(vec2);
		rhs(2) = squareSum(vec0) - squareSum(vec3);

		OVECTOR circumCenter = matrix.fullPivLu().solve(rhs);
#endif

		OVECTOR circumCenter;
		if (ok)
			circumCenter = rhs;

		OVECTOR vec0d = vec0 - circumCenter;
		OREAL circumRadiusSquared = squareSum(vec0d);

		m_circumCenter = circumCenter;
//if (!ok)
//	circumRadiusSquared = 0.0;
		m_circumRadiusSquared = circumRadiusSquared;

		//DebugOutput(
		//	std::string("ok = ") + std::to_string(int(ok)) +
		//	std::string(" circumRadiusSquared = ") + std::to_string(circumRadiusSquared));
	}

	std::vector<BowyerWatson3D::Triangle> BowyerWatson3D::Tetrahedron::getTriangles(BowyerWatson3D & ctx)
	{
		vector<BowyerWatson3D::Triangle> result;
		result.push_back(Triangle(ctx, m_v0, m_v1, m_v2));
		result.push_back(Triangle(ctx, m_v0, m_v1, m_v3));
		result.push_back(Triangle(ctx, m_v0, m_v2, m_v3));
		result.push_back(Triangle(ctx, m_v1, m_v2, m_v3));
		return result;
	}

	bool BowyerWatson3D::Tetrahedron::containsInCircumSphere(const OVECTOR & point)
	{
		OREAL d = m_circumRadiusSquared;
		d -= square(point.X - m_circumCenter.X);
		d -= square(point.Y - m_circumCenter.Y);
		d -= square(point.Z - m_circumCenter.Z);

		if (d > 0.000001) { //!!!!!!
//		if (d > 0.0) { //!!!!!!
			return true;
		}

		return false;
	}

	bool BowyerWatson3D::Tetrahedron::isBounding(BowyerWatson3D & UNUSED(ctx))
	{
		bool v0_bounding = m_v0 < size_t(KnownVertices::COUNT);
		bool v1_bounding = m_v1 < size_t(KnownVertices::COUNT);
		bool v2_bounding = m_v2 < size_t(KnownVertices::COUNT);
		bool v3_bounding = m_v3 < size_t(KnownVertices::COUNT);

		if (v0_bounding || v1_bounding || v2_bounding || v3_bounding)
			return true;
		else
			return false;
	}


	// BOWYER WATSON ALGORITHM IMPLEMENTATION
	// ======================================

	void BowyerWatson3D::makeBoundingTetrahedrons(const vertexCollection & vertices, OREAL tolerance)
	{
		// This function does this:
		// * Finds the bounding box of the input vertices.
		// * Enlarges the bounding box as it may play a role in some edge cases.
		// * Construct a valid 3D delaunay tetrahedration of this box.

		OREAL xMin = std::numeric_limits<OREAL>::max();
		OREAL xMax = std::numeric_limits<OREAL>::lowest();
		OREAL yMin = std::numeric_limits<OREAL>::max();
		OREAL yMax = std::numeric_limits<OREAL>::lowest();
		OREAL zMin = std::numeric_limits<OREAL>::max();
		OREAL zMax = std::numeric_limits<OREAL>::lowest();

		for (const OVECTOR & vertex : vertices) {
			if (vertex.X < xMin) xMin = vertex.X;
			if (vertex.X > xMax) xMax = vertex.X;

			if (vertex.Y < yMin) yMin = vertex.Y;
			if (vertex.Y > yMax) yMax = vertex.Y;

			if (vertex.Z < zMin) zMin = vertex.Z;
			if (vertex.Z > zMax) zMax = vertex.Z;
		}

		OREAL dx = xMax - xMin;
		OREAL dy = yMax - yMin;
		OREAL dz = zMax - zMin;
		OREAL maxD = std::max(dx, std::max(dy, dz));

		OREAL left = xMin - maxD;
		OREAL right = xMax + maxD;
		OREAL top = yMax + maxD;
		OREAL bottom = yMin - maxD;
		OREAL front = zMax + maxD;
		OREAL back = zMin - maxD;

		OVECTOR lbf(left, bottom, front);
		OVECTOR rbf(right, bottom, front);
		OVECTOR rtf(right, top, front);
		OVECTOR ltf(left, top, front);
		OVECTOR lbb(left, bottom, back);
		OVECTOR rbb(right, bottom, back);
		OVECTOR rtb(right, top, back);
		OVECTOR ltb(left, top, back);

		size_t lbfIndex = size_t(KnownVertices::BBOX_LBF);
		size_t rbfIndex = size_t(KnownVertices::BBOX_RBF);
		size_t rtfIndex = size_t(KnownVertices::BBOX_RTF);
		size_t ltfIndex = size_t(KnownVertices::BBOX_LTF);
		size_t lbbIndex = size_t(KnownVertices::BBOX_LBB);
		size_t rbbIndex = size_t(KnownVertices::BBOX_RBB);
		size_t rtbIndex = size_t(KnownVertices::BBOX_RTB);
		size_t ltbIndex = size_t(KnownVertices::BBOX_LTB);

		m_vertices.resize(size_t(KnownVertices::COUNT));
		m_vertices[lbfIndex] = lbf;
		m_vertices[rbfIndex] = rbf;
		m_vertices[rtfIndex] = rtf;
		m_vertices[ltfIndex] = ltf;
		m_vertices[lbbIndex] = lbb;
		m_vertices[rbbIndex] = rbb;
		m_vertices[rtbIndex] = rtb;
		m_vertices[ltbIndex] = ltb;

#if 0
		m_currentTetrahedration.push_back(Tetrahedron(*this, lbfIndex, rbbIndex, lbbIndex, ltbIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, lbfIndex, rbfIndex, rbbIndex, rtfIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, lbfIndex, rtfIndex, ltfIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, rtfIndex, rbbIndex, rtbIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, rtfIndex, lbfIndex, rbbIndex, tolerance));
#else
		m_currentTetrahedration.push_back(Tetrahedron(*this, lbfIndex, rbbIndex, lbbIndex, ltbIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, lbfIndex, rbbIndex, rbfIndex, rtfIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, rtfIndex, ltfIndex, lbfIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, rtfIndex, rtbIndex, rbbIndex, tolerance));
		m_currentTetrahedration.push_back(Tetrahedron(*this, ltbIndex, rtfIndex, lbfIndex, rbbIndex, tolerance));
#endif
	}

	bool BowyerWatson3D::convertTetrahedrationIntoMesh(const std::vector<OVECTOR>& inputVertices, 
		size_t &tetraCount, size_t &verticesCount, size_t &facesCount,
		std::vector<OVECTOR> &vertices, std::vector<int> &faces)
	{
		// CONSTRUCTION OF THE 3DS MAX MESH
		// ================================

		tetraCount = std::count_if(
			m_currentTetrahedration.begin(),
			m_currentTetrahedration.end(),
			[this](Tetrahedron & tetra) { return (tetra.isBounding(*this) == false); }
		);

		verticesCount = 4 * tetraCount;
		facesCount = 4 * tetraCount;

#if 1
	//	vertices = m_vertices;
	//	verticesCount = vertices.size();

		size_t iTetra = 0;
		for (Tetrahedron & tetra : m_currentTetrahedration) {
			if (tetra.isBounding(*this))
				continue;

			OVECTOR vec0 = m_vertices[tetra.m_v0];
			OVECTOR vec1 = m_vertices[tetra.m_v1];
			OVECTOR vec2 = m_vertices[tetra.m_v2];
			OVECTOR vec3 = m_vertices[tetra.m_v3];

#if 1
			int i0 = int(iTetra) * 4 + 0;
			int i1 = int(iTetra) * 4 + 1;
			int i2 = int(iTetra) * 4 + 2;
			int i3 = int(iTetra) * 4 + 3;
#else
			int i0 = tetra.m_v0;
			int i1 = tetra.m_v1;
			int i2 = tetra.m_v2;;
			int i3 = tetra.m_v3;
#endif

			vertices.push_back(vec0);
			vertices.push_back(vec1);
			vertices.push_back(vec2);
			vertices.push_back(vec3);

			faces.push_back(i0);
			faces.push_back(i2);
			faces.push_back(i1);

			faces.push_back(i0);
			faces.push_back(i1);
			faces.push_back(i3);

			faces.push_back(i1);
			faces.push_back(i2);
			faces.push_back(i3);

			faces.push_back(i2);
			faces.push_back(i0);
			faces.push_back(i3);

#else
		vertices.resize(verticesCount,OVECTOR());
		faces.resize(facesCount * 3,-1);

		size_t iTetra = 0;
		for (Tetrahedron & tetra : m_currentTetrahedration) {
			if (tetra.isBounding(*this))
				continue;

			OVECTOR vec0 = m_vertices[tetra.m_v0];
			OVECTOR vec1 = m_vertices[tetra.m_v1];
			OVECTOR vec2 = m_vertices[tetra.m_v2];
			OVECTOR vec3 = m_vertices[tetra.m_v3];

			int i0 = int(iTetra) * 4 + 0;
			int i1 = int(iTetra) * 4 + 1;
			int i2 = int(iTetra) * 4 + 2;
			int i3 = int(iTetra) * 4 + 3;

			vertices[i0] = vec0;
			vertices[i1] = vec1;
			vertices[i2] = vec2;
			vertices[i3] = vec3;

			//result->faces[i0].v[0] = i0;
			//result->faces[i0].v[1] = i1;
			//result->faces[i0].v[2] = i2;

			int i03 = i0 * 3;
			int i13 = i1 * 3;
			int i23 = i2 * 3;
			int i33 = i3 * 3;

			faces[i03] = i0;
			faces[i03 + 1] = i1;
			faces[i03 + 2] = i2;

			faces[i13] = i0;
			faces[i13 + 1] = i1;
			faces[i13 + 2] = i3;

			faces[i23] = i0;
			faces[i23 + 1] = i2;
			faces[i23 + 2] = i3;

			faces[i33] = i1;
			faces[i33 + 1] = i2;
			faces[i33 + 2] = i3;
#endif

			++iTetra;
		}

		return true;
	}

	bool BowyerWatson3D::invoke(const std::vector<OVECTOR>& inputVertices, OREAL tolerance,
		size_t &tetraCount, size_t &verticesCount, size_t &facesCount,
		std::vector<OVECTOR> &vertices, std::vector<int> &faces)
	{
		// PREPARATION PHASE
		// =================

		// Calculate the initial triangulation which bounds the input vertices.
		makeBoundingTetrahedrons(inputVertices,tolerance);


		// Insert the input vertices.
		m_vertices.insert(m_vertices.end(), inputVertices.begin(), inputVertices.end());

		// Sort the input data vertices by x-coordinate.
		size_t firstVertexIndex = size_t(KnownVertices::COUNT);
		auto beginIt = m_vertices.begin() + firstVertexIndex;
		std::sort(beginIt, m_vertices.end(), compareVectorByXCoord);


		// INSERTING THE VERTICES
		// ======================

		size_t totalVertexCount = m_vertices.size();
		for (size_t iVertex = firstVertexIndex; iVertex < totalVertexCount; ++iVertex) {
			OVECTOR & vertex = m_vertices[iVertex];

			vector<Triangle> badTriangles;

			size_t tetraCount = m_currentTetrahedration.size();
			for (size_t iTetra = 0; iTetra < tetraCount; ++iTetra) {
				Tetrahedron & tetra = m_currentTetrahedration[iTetra];

				if (tetra.containsInCircumSphere(vertex)) {
					// Tetrahedron is bad, it must be cut out.
					tetra.m_isBad = true;
					auto tetraTriangles = tetra.getTriangles(*this);
					badTriangles.insert(badTriangles.end(), tetraTriangles.begin(), tetraTriangles.end());
				}
			}

			// Simply remove all the bad tetrahedrons.
			m_currentTetrahedration.erase(
				std::remove_if(
					m_currentTetrahedration.begin(),
					m_currentTetrahedration.end(),
					[this](const Tetrahedron & t) { return t.m_isBad; }
				),
				m_currentTetrahedration.end()
			);

			// Construct the polytope that forms the boundary of the bad tetrahedrons
			// and create new tetrahedrons from this polytope.
			std::sort(badTriangles.begin(), badTriangles.end());
			for_each_nonrepeating(
				badTriangles.begin(),
				badTriangles.end(),
				[this, iVertex, tolerance](Triangle & triangle) {
					m_currentTetrahedration.push_back(triangle.formTetrahedron(*this,iVertex,tolerance));
				}
			);
		}

		return convertTetrahedrationIntoMesh(inputVertices,tetraCount,verticesCount,facesCount,
			vertices,faces);
	}

}