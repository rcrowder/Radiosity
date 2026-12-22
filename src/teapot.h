#pragma once
#include "scene.h"

#include <array>
#include <vector>

namespace Teapot {

// Tessellate the Utah/Newell teapot (32 bicubic Bézier patches) and add it
// as radiosity scene geometry.
//
// Parameters:
//   scene   — target scene; faces[] and patches[] are extended in-place.
//   origin  — 3-D position of the teapot base centre (bottom of the body).
//   scale   — uniform scale applied to the canonical teapot coordinates.
//             The canonical teapot fits in a ≈ 2×2×3 unit bounding box;
//             scale=0.065 gives a ~130 mm tall teapot at Cornell scale.
//   divs    — tessellation subdivisions per Bézier patch side (default 6).
//             Each of the 32 patches produces divs² quads, so the total
//             patch count is 32 × divs².
//   reflectance — surface reflectance of the teapot material.
//   is_box  — passed to Face::is_box (set true so the teapot is included in
//             the box-geometry rendering pass and polygon-offset correctly).
//   face_id — grouping id for smoothing; must be unique per object.
//             Negative (default) uses scene.faces.size().
void addToScene(Scene& scene,
                Vec3  origin,
                float scale,
                Vec3  reflectance,
                int   divs   = 6,
                bool  is_box = true,
                int   face_id = -1);

// The teapot rebuilt with `around`×`along` quads per Bézier patch (32 patches),
// as outward-facing triangles in GLUT's coordinates (+Y up, spout on +X, body
// bottom at y = -0.7875).  The captured mesh has 7×7.
std::vector<std::array<Vec3, 3>> tessellate(int around, int along);

} // namespace Teapot
