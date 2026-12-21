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
#include <cmath>
#include <algorithm>

#include "tpoint.h"

/*******************************************************************************
  Extended marching cubes
*******************************************************************************/



/** Estimate surface normal at edge crossing p using central differences.
  Replace `evalSDF` with your octree trilinear SDF lookup function. */
template <typename SDFFunc>
Vec3 estimateNormal(const Vec3& p, float eps, SDFFunc evalSDF) {
    float dx = evalSDF({p.x + eps, p.y, p.z}) - evalSDF({p.x - eps, p.y, p.z});
    float dy = evalSDF({p.x, p.y + eps, p.z}) - evalSDF({p.x, p.y - eps, p.z});
    float dz = evalSDF({p.x, p.y, p.z + eps}) - evalSDF({p.x, p.y, p.z - eps});
    return normalize({dx, dy, dz});
}

// 2. Check if the cell's edge normals diverge enough to indicate a sharp crease/corner
bool hasSharpFeature(const std::vector<Vec3>& normals, float angleThresholdDeg = 30.0f) {
    float cosThresh = std::cos(angleThresholdDeg * 3.14159265f / 180.0f);
    for (size_t i = 0; i < normals.size(); ++i) {
        for (size_t j = i + 1; j < normals.size(); ++j) {
            if (dot(normals[i], normals[j]) < cosThresh) {
                return true;
            }
        }
    }
    return false;
}

// 3. Solve for the sharp intersection point via iterative tangent-plane projection
Vec3 solveSharpVertex(
    const std::vector<Vec3>& points,
    const std::vector<Vec3>& normals,
    const Vec3& cellMin,
    const Vec3& cellMax,
    int iterations = 15,
    float stepSize = 0.25f) 
{
    // Start at the mass point (average of edge crossings)
    Vec3 x = {0.0f, 0.0f, 0.0f};
    for (const auto& p : points) x = x + p;
    x = x * (1.0f / static_cast<float>(points.size()));

    // Gradient descent minimizing sum of squared distances to tangent planes
    for (int iter = 0; iter < iterations; ++iter) {
        Vec3 grad = {0.0f, 0.0f, 0.0f};
        for (size_t i = 0; i < points.size(); ++i) {
            float signedDistToPlane = dot(normals[i], x - points[i]);
            grad = grad + normals[i] * signedDistToPlane;
        }
        x = x - grad * stepSize;

        // Clamp inside the octree cell to prevent vertex escape on acute angles
        x.x = std::clamp(x.x, cellMin.x, cellMax.x);
        x.y = std::clamp(x.y, cellMin.y, cellMax.y);
        x.z = std::clamp(x.z, cellMin.z, cellMax.z);
    }
    return x;
}

// 4. Edge-flip helper for post-processing adjacent triangles along a shared cell face
// Given quad (v0, v1, v2, v3) split along diagonal (v0, v2), flip to (v1, v3)
// if v1 and v3 are both inserted sharp vertices.
bool shouldFlipEdge(bool v0IsSharp, bool v1IsSharp, bool v2IsSharp, bool v3IsSharp) {
    // Flip if the current diagonal (v0-v2) is NOT a ridge between two sharp vertices,
    // while the opposite diagonal (v1-v3) connects two sharp vertices.
    return (!v0IsSharp || !v2IsSharp) && (v1IsSharp && v3IsSharp);
}

