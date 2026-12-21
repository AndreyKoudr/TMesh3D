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

#pragma once

#include "OOctree.h"

namespace delaunay {


	/// \brief Interface class for general 3D delaunay algorithm that can be invoked on collection
	/// of vertices.
	class IDelaunay3D {
	public:
		/// \brief Invoke the algorithm. Constructs the tetrahedration that is returned in form of 
		/// Mesh instance. (The caller is responsible for freeing the returned Mesh)
	};

	/// \brief Implementation class of Bowyer-Watson algorithm for construction of 3D delaunay 
	/// triangulation (tetrahedration).
	class BowyerWatson3D : public IDelaunay3D {
	public:
		struct Tetrahedron;		// forward declaration

		/// Structure representing a triangle formed by three vertices.
		struct Triangle {
			size_t m_v0;	///< Index of the first vertex.
			size_t m_v1;	///< Index of the second vertex.
			size_t m_v2;	///< Index of the third vertex.

			Triangle(BowyerWatson3D & ctx, size_t v0, size_t v1, size_t v2);

			/// Forms a new tetrahedron by connecting this triangle with a vertex.
			Tetrahedron formTetrahedron(BowyerWatson3D & ctx, size_t vertex, OREAL tolerance);
		};

		struct Tetrahedron {
			size_t m_v0;	///< Index of the first vertex.
			size_t m_v1;	///< Index of the second vertex.
			size_t m_v2;	///< Index of the third vertex.
			size_t m_v3;	///< Index of the fourth vertex.

			OVECTOR m_circumCenter;							///< Cached center of circumscribed sphere.
			OREAL m_circumRadiusSquared = 0.0;	///< Cached squared radius of circumscribed sphere.
			bool m_isBad = false;								///< A flag that marks to-be-deleted tetrahedrons.

			Tetrahedron(BowyerWatson3D & ctx, size_t v0, size_t v1, size_t v2, size_t v3, OREAL tolerance);

			/// Returns collection of all the triangles of this tetrahedron.
			std::vector<Triangle> getTriangles(BowyerWatson3D & ctx);

			/// \brief Checks whether the given point is contained inside the circumscribed sphere 
			/// of this tetrahedron. 
			bool containsInCircumSphere(const OVECTOR & point);

			/// \brief Tells if this tetrahedron contains the virtual bounding vertex, i.e. it is 
			/// not a part of the returned tetrahedration.
			bool isBounding(BowyerWatson3D & ctx);
		};

	private:
		using vertexCollection = std::vector<OVECTOR>;
		using triangleCollection = std::vector<Triangle>;
		using tetraCollection = std::vector<Tetrahedron>;

		/// The input vertices that are to be triangulated.
		vertexCollection m_vertices = std::vector<OVECTOR>();
		/// Current tetrahedration. After each vertex insertion it should hold valid 3D delaunay
		/// tetrahedration.
		tetraCollection m_currentTetrahedration = std::vector<Tetrahedron>();

		/// \brief Construct the starting tetrahedration that contains all the input vertices. 
		///
		/// This is needed because each step of the Bowyer-Watson algorithm needs a correct delaunay
		/// tetrahedration to work on. So the first step must be supplied this artificially created
		/// tetrahedration.
		void makeBoundingTetrahedrons(const vertexCollection & vertices, OREAL tolerance);

		/** Create mesh. vertices are 4 per every tetra, faces are 4 each of 3 node numbers for every tetra
			i.e. 12 per tetra. */
		bool convertTetrahedrationIntoMesh(const std::vector<OVECTOR> &inputVertices,
			size_t &tetraCount, size_t &verticesCount, size_t &facesCount,
			std::vector<OVECTOR> &vertices, std::vector<int> &faces);


	public:

		bool invoke(const std::vector<OVECTOR>& inputVertices, OREAL tolerance,
			size_t &tetraCount, size_t &verticesCount, size_t &facesCount,
			std::vector<OVECTOR> &vertices, std::vector<int> &faces);

		virtual ~BowyerWatson3D() {}
	};

}