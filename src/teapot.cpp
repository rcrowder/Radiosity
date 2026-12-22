#include "teapot.h"

#include <algorithm>

/*
 * Utah Teapot — captured triangle mesh
 * ----------------------------------------
 * Triangle mesh for 3 136 triangles captured from glutSolidTeapot(1.0) via
 * GL_FEEDBACK with an orthographic projection, preserving object-space
 * coordinates.
 *
 * GLUT teapot (size = 1.0) coordinate system:
 *   +Y  up
 *   Body bottom  y ~ -0.7875   (GLUT_Y_MIN)
 *   Body top     y ~ +0.7875
 *   Total height ~ 1.575 = Newell canonical height (3.15) / 2
 *   Spout on +X side; handle on -X side; body rotationally symmetric in Z.
 *
 * addToScene() applies a normalisation factor of 2.0 so that the externally
 * supplied `scale` parameter has the same meaning as in the original Bezier-
 * patch implementation (scale = 0.054 -> teapot ~ 94 mm tall in scene).
 */

// Include the auto-generated vertex table (TEAPOT_TRIS[][3], TEAPOT_NTRIS).
#include "teapot_tris.inc"

namespace Teapot {

void addToScene(Scene&  scene,
                Vec3    origin,
                float   scale,
                Vec3    reflectance,
                int     /*divs*/,   // unused; tessellation fixed by capture
                bool    /*is_box*/,
                int     face_id)
{
    // Body bottom is at y = -0.7875 in GLUT object space.  Shift so that the
    // bottom lands exactly at origin.y.  Multiply by NORM so that
    // scale == 0.054 gives the same physical height as the old Bezier code.
    constexpr float Y_MIN = -0.7875f;   // GLUT body bottom y
    constexpr float NORM  =  2.0f;      // GLUT height 1.575 -> Newell height 3.15

    const Vec3 black{};

    // Default the grouping face_id to the current face count.  We do NOT push
    // a Face into scene.faces — doing so would cause meshUniform / DiscMesh to
    // re-mesh the registration quad into a flat horizontal disc and clear the
    // teapot triangle patches.  The Shepard interpolator in render.cpp builds
    // its by_face map directly from patches (not from faces[]), so a Face entry
    // is not required.
    if (face_id < 0)
        face_id = static_cast<int>(scene.faces.size());

    // Transform: GLUT object coords -> scene coords
    //   x_scene =  v[0]          * NORM * scale + origin.x
    //   y_scene = (v[1] - Y_MIN) * NORM * scale + origin.y
    //   z_scene =  v[2]          * NORM * scale + origin.z
    const float ks = NORM * scale;
    auto xfm = [&](const float* v) -> Vec3 {
        return {
             v[0]          * ks + origin.x,
            (v[1] - Y_MIN) * ks + origin.y,
             v[2]          * ks + origin.z
        };
    };

    // Emit each captured triangle as a degenerate quad (v3 = v2).
    // With v3 = v2:
    //   normal = (v1-v0) x (v2-v0)   (correct triangle normal)
    //   area   = 0.5 * |(v2-v0) x (v1-v0)|  (correct triangle area)
    // Both computed correctly by Scene::addPatch.
    for (int i = 0; i < TEAPOT_NTRIS; ++i) {
        const float* a = TEAPOT_TRIS[i * 3 + 0];
        const float* b = TEAPOT_TRIS[i * 3 + 1];
        const float* c = TEAPOT_TRIS[i * 3 + 2];

        const Vec3 v0 = xfm(a);
        const Vec3 v1 = xfm(b);
        const Vec3 v2 = xfm(c);

        // Skip degenerate triangles (zero area after transform)
        if ((v1 - v0).cross(v2 - v0).length() < 1e-10f) continue;

        // The capture is wound clockwise seen from outside; swap v1 and v2 so
        // that the patch normal points outwards.
        scene.addPatch(v0, v2, v1, v1, black, reflectance, face_id);
    }
}

// ---- Retessellation --------------------------------------------------------
// The capture holds each bicubic patch as a grid of 7×7 quads, evaluated at
// even parameter steps.  A cubic is fixed by any four of its points, so four
// rows and columns of the grid give back the exact patch.

static constexpr int GRID    = 7;                  // quads per side in the capture
static constexpr int PATCHES = 32;
static constexpr int KEY[4]  = {0, 2, 5, 7};       // grid lines used to rebuild a patch

// Lagrange weights of the four key lines at parameter t in [0, 1].
static std::array<float, 4> cubicWeights(float t)
{
    std::array<float, 4> w{};
    for (int i = 0; i < 4; ++i) {
        w[i] = 1.f;
        for (int j = 0; j < 4; ++j)
            if (j != i) w[i] *= (t * GRID - KEY[j]) / static_cast<float>(KEY[i] - KEY[j]);
    }
    return w;
}

// Captured point on grid line `row` (along) and `col` (around) of a patch.
static Vec3 captured(int patch, int row, int col)
{
    // Quads run along each row; quad (r, c) is triangles (a, b, c') (a, c', d) with
    // a = (r, c), b = (r+1, c), c' = (r+1, c+1), d = (r, c+1).
    const int r = std::min(row, GRID - 1), c = std::min(col, GRID - 1);
    const int triangle = patch * 2 * GRID * GRID + 2 * (r * GRID + c);
    const int corner   = (row > r) ? (col > c ? 2 : 1) : (col > c ? 5 : 0);
    const float* v = TEAPOT_TRIS[triangle * 3 + corner];
    return {v[0], v[1], v[2]};
}

std::vector<std::array<Vec3, 3>> tessellate(int around, int along)
{
    static_assert(TEAPOT_NTRIS == PATCHES * 2 * GRID * GRID, "unexpected teapot capture");
    std::vector<std::array<Vec3, 3>> out;
    for (int patch = 0; patch < PATCHES; ++patch) {
        auto point = [&](int row, int col) {
            const auto wr = cubicWeights(static_cast<float>(row) / along);
            const auto wc = cubicWeights(static_cast<float>(col) / around);
            Vec3 p;
            for (int i = 0; i < 4; ++i)
                for (int j = 0; j < 4; ++j)
                    p += captured(patch, KEY[i], KEY[j]) * (wr[i] * wc[j]);
            return p;
        };
        // The capture is wound clockwise from outside, so reverse each triangle.
        auto add = [&](const Vec3& a, const Vec3& b, const Vec3& c) {
            if ((b - a).cross(c - a).length() > 1e-7f) out.push_back({a, c, b});
        };
        for (int r = 0; r < along; ++r)
            for (int c = 0; c < around; ++c) {
                const Vec3 p00 = point(r, c), p10 = point(r + 1, c),
                           p11 = point(r + 1, c + 1), p01 = point(r, c + 1);
                add(p00, p10, p11);
                add(p00, p11, p01);
            }
    }
    return out;
}

} // namespace Teapot
