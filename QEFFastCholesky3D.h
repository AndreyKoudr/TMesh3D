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
  3x3 Fast Cholesky QEF solver for dual contouring 
  (Google search AI) 
*******************************************************************************/

template <typename T> class FastCholeskyQEF3D {
public:
    void reset() {
        ata_ = {};
        atb_ = {};
        mass_point_ = {};
        count_ = 0;
    }

    // Add edge intersection point p and unit surface normal n
    void addPlane(const TPoint<T>& p, const TPoint<T>& n) {
        ata_[0] += n.X * n.X; // (0,0)
        ata_[1] += n.X * n.Y; // (0,1)
        ata_[2] += n.X * n.Z; // (0,2)
        ata_[3] += n.Y * n.Y; // (1,1)
        ata_[4] += n.Y * n.Z; // (1,2)
        ata_[5] += n.Z * n.Z; // (2,2)

        const T d = n.dot(p);
        atb_.X += n.X * d;
        atb_.Y += n.Y * d;
        atb_.Z += n.Z * d;

        mass_point_ = mass_point_ + p;
        ++count_;
    }

    // Solve QEF with Tikhonov regularization + bounding-box ray clamping.
    // reg: regularization weight (1e-3 to 1e-2 handles flat/crease rank deficiency)
    TPoint<T> solve(const TPoint<T>& cell_min, const TPoint<T>& cell_max, T reg = 1e-3) const {
        if (count_ == 0) {
            return (cell_min + cell_max) * 0.5;
        }

        const TPoint<T> mp = mass_point_ * (1.0 / static_cast<T>(count_));

        // Shift origin to mass point mp:
        // Solve (A^T A + reg * I) * dx = A^T b - A^T A * mp
        const TPoint<T> rhs = {
            atb_.X - (ata_[0] * mp.X + ata_[1] * mp.Y + ata_[2] * mp.Z),
            atb_.Y - (ata_[1] * mp.X + ata_[3] * mp.Y + ata_[4] * mp.Z),
            atb_.Z - (ata_[2] * mp.X + ata_[4] * mp.Y + ata_[5] * mp.Z)
        };

        // Regularized symmetric matrix M = A^T A + reg * I
        const T m00 = ata_[0] + reg;
        const T m01 = ata_[1];
        const T m02 = ata_[2];
        const T m11 = ata_[3] + reg;
        const T m12 = ata_[4];
        const T m22 = ata_[5] + reg;

        // Analytical 3x3 Cholesky factorization: M = L * L^T
        const T l00 = std::sqrt(m00);
        const T inv_l00 = 1.0 / l00;
        const T l10 = m01 * inv_l00;
        const T l20 = m02 * inv_l00;

        const T l11 = std::sqrt(std::max(1e-18, m11 - l10 * l10));
        const T inv_l11 = 1.0 / l11;
        const T l21 = (m12 - l20 * l10) * inv_l11;

        const T l22 = std::sqrt(std::max(1e-18, m22 - l20 * l20 - l21 * l21));
        const T inv_l22 = 1.0 / l22;

        // Forward substitution: L * y = rhs
        const T y0 = rhs.X * inv_l00;
        const T y1 = (rhs.Y - l10 * y0) * inv_l11;
        const T y2 = (rhs.Z - l20 * y0 - l21 * y1) * inv_l22;

        // Backward substitution: L^T * dx = y
        const T dx2 = y2 * inv_l22;
        const T dx1 = (y1 - l21 * dx2) * inv_l11;
        const T dx0 = (y0 - l10 * dx1 - l20 * dx2) * inv_l00;

        const TPoint<T> target = {mp.X + dx0, mp.Y + dx1, mp.Z + dx2};
        return clampRayToBox(mp, target, cell_min, cell_max);
    }

private:
    std::array<T, 6> ata_{};
    TPoint<T> atb_{};
    TPoint<T> mass_point_{};
    int count_ = 0;

    // Clamps segment [origin -> target] to [bmin, bmax], falling back to axis clamp if needed
    static TPoint<T> clampRayToBox(const TPoint<T>& origin, const TPoint<T>& target,
                              const TPoint<T>& bmin, const TPoint<T>& bmax) {
        if (target.X >= bmin.X && target.X <= bmax.X &&
            target.Y >= bmin.Y && target.Y <= bmax.Y &&
            target.Z >= bmin.Z && target.Z <= bmax.Z) {
            return target;
        }

        // Ensure origin is inside box before ray-clipping
        TPoint<T> p0 = origin;
        LIMIT(p0.X, bmin.X, bmax.X);
        LIMIT(p0.Y, bmin.Y, bmax.Y);
        LIMIT(p0.Z, bmin.Z, bmax.Z);

        //const TPoint<T> p0 = {
        //    std::clamp(origin.X, bmin.X, bmax.X),
        //    std::clamp(origin.Y, bmin.Y, bmax.Y),
        //    std::clamp(origin.Z, bmin.Z, bmax.Z)
        //};

        const TPoint<T> dir = target - p0;
        T t_max = 1.0;

        auto clipAxis = [&](T o, T d, T lo, T hi) {
            if (std::abs(d) > 1e-15) {
                const T t1 = (lo - o) / d;
                const T t2 = (hi - o) / d;
                const T t_exit = std::max(t1, t2);
                if (t_exit >= 0.0) {
                    t_max = std::min(t_max, t_exit);
                }
            }
        };

        clipAxis(p0.X, dir.X, bmin.X, bmax.X);
        clipAxis(p0.Y, dir.Y, bmin.Y, bmax.Y);
        clipAxis(p0.Z, dir.Z, bmin.Z, bmax.Z);

        LIMIT(t_max, 0.0, 1.0);
        TPoint<T> clamped = p0 + dir * t_max;
        //TPoint<T> clamped = p0 + dir * std::clamp(t_max, 0.0, 1.0);
        // Final floating-point safety clamp
        LIMIT(clamped.X, bmin.X, bmax.X);
        LIMIT(clamped.Y, bmin.Y, bmax.Y);
        LIMIT(clamped.Z, bmin.Z, bmax.Z);

        //clamped.X = std::clamp(clamped.X, bmin.X, bmax.X);
        //clamped.Y = std::clamp(clamped.Y, bmin.Y, bmax.Y);
        //clamped.Z = std::clamp(clamped.Z, bmin.Z, bmax.Z);
        return clamped;
    }
};
