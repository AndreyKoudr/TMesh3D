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
#include <array>
#include <cmath>
#include <algorithm>

#include "tpoint.h"


/*******************************************************************************
  3x3 Quadratic Error Functions QEF solver for dual contouring 
  (Google search AI) 


  Fast Exact SDF + Exact Normals from Triangles

To keep sharp edges razor-sharp in Dual Contouring, never compute gradients via 
finite differences across octree nodes—that rounds off corners. Instead:
1. Broadphase (BVH or Octree Triangle Buckets): Since you already have a refined 
  octree, store triangle indices in the leaf cells they overlap (plus a 1-cell 
  halo).
2. Signed Distance at Octree Nodes: Compute exact point-to-triangle distance 
  using angle-weighted pseudonormals (Bærentzen & Aanæs method):
	• Closest point on triangle interior → use face normal.
	• Closest point on triangle edge → use average of the two adjacent face 
  normals.
	• Closest point on triangle vertex → use angle-weighted sum of incident face 
  normals.
	• The sign of n_pseudo * (x_node - x_closest) gives an exact, watertight 
  inside/outside sign even on sharp corners and thin features.
3. Exact Hermite Data on Crossing Edges: For any octree edge where the node SDF 
  changes sign, find the closest point on the input triangles to the edge's 
  zero-crossing point (or intersect the octree edge segment directly with the 
  local triangles) and grab that triangle's exact face normal n_i.
*******************************************************************************/

template <typename T> class QEFSolver3D {
public:
    void reset() {
        ata_ = {};
        atb_ = {};
        mass_point_ = {};
        btb_ = 0.0;
        count_ = 0;
    }

    // Add an edge-surface intersection point p and unit surface normal n
    void addPlane(const TPoint<T>& p, const TPoint<T>& n) {
        // Accumulate A^T * A (upper triangle of 3x3 symmetric matrix)
        ata_[0] += n.X * n.X; // (0,0)
        ata_[1] += n.X * n.Y; // (0,1)
        ata_[2] += n.X * n.Z; // (0,2)
        ata_[3] += n.Y * n.Y; // (1,1)
        ata_[4] += n.Y * n.Z; // (1,2)
        ata_[5] += n.Z * n.Z; // (2,2)

        // Accumulate A^T * b where b_i = n_i . p_i
        const T d = n * p;
        atb_.X += n.X * d;
        atb_.Y += n.Y * d;
        atb_.Z += n.Z * d;

        btb_ += d * d;
        mass_point_ = mass_point_ + p;
        ++count_;
    }

    // Solves for the optimal vertex inside [cell_min, cell_max].
    // threshold: relative singular value cutoff (0.01 - 0.1 works well for sharp features)
    TPoint<T> solve(const TPoint<T>& cell_min, const TPoint<T>& cell_max, T threshold = 0.05) const {
        if (count_ == 0) {
            return (cell_min + cell_max) * 0.5;
        }

        const TPoint<T> mp = mass_point_ * (1.0 / static_cast<T>(count_));

        // Shift origin to mass point mp for numerical stability and minimum-norm bias:
        // Minimize || A * (x - mp) - (b - A * mp) ||^2
        const TPoint<T> ata_mp = mulATA(mp);
        const TPoint<T> rhs = atb_ - ata_mp;

        // Eigen-decompose 3x3 symmetric matrix A^T * A = V * diag(lambda) * V^T
        T M[3][3] = {
            {ata_[0], ata_[1], ata_[2]},
            {ata_[1], ata_[3], ata_[4]},
            {ata_[2], ata_[4], ata_[5]}
        };
        T V[3][3] = {
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {0.0, 0.0, 1.0}
        };

        jacobiEigen3x3(M, V);

        const T evals[3] = {M[0][0], M[1][1], M[2][2]};
        const T max_eval = std::max({evals[0], evals[1], evals[2], 1e-12});
        const T cutoff = max_eval * (threshold * threshold);

        // Pseudoinverse solution: dx = V * diag(1/lambda_i) * V^T * rhs
        const T r[3] = {rhs.X, rhs.Y, rhs.Z};
        T dx[3] = {0.0, 0.0, 0.0};

        for (int i = 0; i < 3; ++i) {
            if (evals[i] > cutoff) {
                const T vt_r = V[0][i] * r[0] + V[1][i] * r[1] + V[2][i] * r[2];
                const T coeff = vt_r / evals[i];
                dx[0] += V[0][i] * coeff;
                dx[1] += V[1][i] * coeff;
                dx[2] += V[2][i] * coeff;
            }
        }

        TPoint<T> result = {mp.X + dx[0], mp.Y + dx[1], mp.Z + dx[2]};

        // Guard against vertices shooting outside the parent octree cell
        if (!isInside(result, cell_min, cell_max)) {
            // Option A: Clamp to cell bounds (preserves sharp edges near cell boundary)
            LIMIT(result.X, cell_min.X, cell_max.X);
            LIMIT(result.Y, cell_min.Y, cell_max.Y);
            LIMIT(result.Z, cell_min.Z, cell_max.Z);
            //result.X = std::clamp(result.X, cell_min.X, cell_max.X);
            //result.Y = std::clamp(result.Y, cell_min.Y, cell_max.Y);
            //result.Z = std::clamp(result.Z, cell_min.Z, cell_max.Z);
        }

        return result;
    }

    // Optional: evaluate residual error E(x) = x^T A^T A x - 2 x^T A^T b + b^T b
    T evaluateError(const TPoint<T>& x) const {
        const TPoint<T> ax = mulATA(x);
        return x.dot(ax) - 2.0 * x.dot(atb_) + btb_;
    }

private:
    std::array<T, 6> ata_{}; // [00, 01, 02, 11, 12, 22]
    TPoint<T> atb_{};
    TPoint<T> mass_point_{};
    T btb_ = 0.0;
    int count_ = 0;

    TPoint<T> mulATA(const TPoint<T>& v) const {
        return {
            ata_[0] * v.X + ata_[1] * v.Y + ata_[2] * v.Z,
            ata_[1] * v.X + ata_[3] * v.Y + ata_[4] * v.Z,
            ata_[2] * v.X + ata_[4] * v.Y + ata_[5] * v.Z
        };
    }

    static bool isInside(const TPoint<T>& p, const TPoint<T>& bmin, const TPoint<T>& bmax) {
        return p.X >= bmin.X && p.X <= bmax.X &&
               p.Y >= bmin.Y && p.Y <= bmax.Y &&
               p.Z >= bmin.Z && p.Z <= bmax.Z;
    }

    // Cyclic Jacobi eigensolver for a 3x3 real symmetric matrix (converges in ~4-6 sweeps)
    static void jacobiEigen3x3(T A[3][3], T V[3][3]) {
        constexpr int max_sweeps = 15;
        for (int sweep = 0; sweep < max_sweeps; ++sweep) {
            const T off_diag = std::abs(A[0][1]) + std::abs(A[0][2]) + std::abs(A[1][2]);
            if (off_diag < 1e-15) break;

            for (int p = 0; p < 2; ++p) {
                for (int q = p + 1; q < 3; ++q) {
                    const T apq = A[p][q];
                    if (std::abs(apq) < 1e-16) continue;

                    const T app = A[p][p];
                    const T aqq = A[q][q];
                    const T tau = (aqq - app) / (2.0 * apq);
                    const T t = (tau >= 0.0)
                        ?  1.0 / (tau + std::sqrt(1.0 + tau * tau))
                        : -1.0 / (-tau + std::sqrt(1.0 + tau * tau));

                    const T c = 1.0 / std::sqrt(1.0 + t * t);
                    const T s = t * c;

                    A[p][p] = app - t * apq;
                    A[q][q] = aqq + t * apq;
                    A[p][q] = A[q][p] = 0.0;

                    for (int k = 0; k < 3; ++k) {
                        if (k != p && k != q) {
                            const T akp = A[k][p];
                            const T akq = A[k][q];
                            A[k][p] = A[p][k] = c * akp - s * akq;
                            A[k][q] = A[q][k] = s * akp + c * akq;
                        }
                        const T vkp = V[k][p];
                        const T vkq = V[k][q];
                        V[k][p] = c * vkp - s * vkq;
                        V[k][q] = s * vkp + c * vkq;
                    }
                }
            }
        }
    }
};
