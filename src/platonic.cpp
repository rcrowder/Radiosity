#include "platonic.h"
#include <cmath>

/*
 * Platonic solids — exact closed-form vertex / face data.
 *
 * Convention (shared with Teapot::addToScene):
 *   - Triangles are emitted as degenerate quads (v3 = v2).
 *   - No Scene::faces entry is pushed; callers supply face_id directly.
 *   - "origin" is the base centre of the solid's bounding box (bottom middle).
 *   - "scale"  is the desired edge length in scene units.
 *
 * All five solids rest on a flat face (or apex-down) at origin.y.
 * The centroid is projected onto (origin.x, origin.z).
 *
 * Winding: CCW when viewed from outside the solid (outward normals).
 */

namespace Platonic {

// Emit one CCW triangle as a degenerate quad.
static void emit_tri(Scene& scene,
                     Vec3 a, Vec3 b, Vec3 c,
                     Vec3 reflectance, int face_id)
{
    scene.addPatch(a, b, c, c, {}, reflectance, face_id);
}

// Map a canonical vertex to scene coordinates.
//   cx,cy,cz : centroid in canonical space (place over origin.x/z)
//   ymin     : lowest canonical y (maps to origin.y)
//   s        : uniform scale
static Vec3 place(float vx, float vy, float vz,
                  float cx, float /*cy*/, float cz,
                  float ymin,
                  Vec3 origin, float s)
{
    return {
        origin.x + (vx - cx) * s,
        origin.y + (vy - ymin) * s,
        origin.z + (vz - cz) * s
    };
}

// ===========================================================================
// Tetrahedron  (edge length = 1 canonical)
//   Flat equilateral base on xz-plane at y=0, apex above.
//   Base circumradius = 1/√3 for unit edge.
//   Height = √(2/3) for unit edge.
// ===========================================================================
void addTetrahedron(Scene& scene, Vec3 origin, float scale,
                    Vec3 reflectance, int face_id)
{
    const float R  = 1.f / std::sqrt(3.f);         // base circumradius (edge=1)
    const float h  = std::sqrt(2.f / 3.f);         // height (edge=1)
    const float c  = -0.5f;                         // cos(120°)
    const float ss = std::sqrt(3.f) * 0.5f;        // sin(120°)

    struct V { float x, y, z; };
    const V raw[4] = {
        { R,           0.f,  0.f      },  // A
        { R * c,       0.f,  R * ss   },  // B
        { R * c,       0.f, -R * ss   },  // C
        { 0.f,         h,    0.f      },  // D apex
    };

    // centroid in xz = (0,0), base at y=0
    auto v = [&](int i) {
        return place(raw[i].x, raw[i].y, raw[i].z,
                     0.f, 0.f, 0.f, 0.f, origin, scale);
    };

    // 4 faces, CCW from outside:
    emit_tri(scene, v(0), v(1), v(2), reflectance, face_id);  // base (-Y)
    emit_tri(scene, v(0), v(3), v(1), reflectance, face_id);
    emit_tri(scene, v(1), v(3), v(2), reflectance, face_id);
    emit_tri(scene, v(2), v(3), v(0), reflectance, face_id);
}

// ===========================================================================
// Cube  (edge length = 2 canonical: corners at ±1)
//   scale = desired_edge / 2
// ===========================================================================
void addCube(Scene& scene, Vec3 origin, float scale,
             Vec3 reflectance, int face_id)
{
    const float s = scale * 0.5f;

    struct V { float x, y, z; };
    constexpr V raw[8] = {
        {-1.f, -1.f, -1.f}, // 0
        { 1.f, -1.f, -1.f}, // 1
        { 1.f,  1.f, -1.f}, // 2
        {-1.f,  1.f, -1.f}, // 3
        {-1.f, -1.f,  1.f}, // 4
        { 1.f, -1.f,  1.f}, // 5
        { 1.f,  1.f,  1.f}, // 6
        {-1.f,  1.f,  1.f}, // 7
    };

    auto v = [&](int i) {
        return place(raw[i].x, raw[i].y, raw[i].z,
                     0.f, 0.f, 0.f, -1.f, origin, s);
    };

    // Bottom (-Y), Top (+Y), Front (-Z), Back (+Z), Left (-X), Right (+X)
    emit_tri(scene, v(0), v(5), v(4), reflectance, face_id);
    emit_tri(scene, v(0), v(1), v(5), reflectance, face_id);
    emit_tri(scene, v(3), v(6), v(2), reflectance, face_id);
    emit_tri(scene, v(3), v(7), v(6), reflectance, face_id);
    emit_tri(scene, v(0), v(2), v(1), reflectance, face_id);
    emit_tri(scene, v(0), v(3), v(2), reflectance, face_id);
    emit_tri(scene, v(4), v(6), v(7), reflectance, face_id);
    emit_tri(scene, v(4), v(5), v(6), reflectance, face_id);
    emit_tri(scene, v(0), v(7), v(3), reflectance, face_id);
    emit_tri(scene, v(0), v(4), v(7), reflectance, face_id);
    emit_tri(scene, v(1), v(6), v(5), reflectance, face_id);
    emit_tri(scene, v(1), v(2), v(6), reflectance, face_id);
}

// ===========================================================================
// Octahedron  (edge = √2 canonical: vertices at ±1 on axes)
//   Resting on bottom apex (vertex 3 at y=−1).
// ===========================================================================
void addOctahedron(Scene& scene, Vec3 origin, float scale,
                   Vec3 reflectance, int face_id)
{
    const float s = scale / std::sqrt(2.f);

    struct V { float x, y, z; };
    constexpr V raw[6] = {
        { 1.f,  0.f,  0.f}, // 0 +X
        {-1.f,  0.f,  0.f}, // 1 -X
        { 0.f,  1.f,  0.f}, // 2 +Y apex (top)
        { 0.f, -1.f,  0.f}, // 3 -Y apex (bottom, resting point)
        { 0.f,  0.f,  1.f}, // 4 +Z
        { 0.f,  0.f, -1.f}, // 5 -Z
    };

    auto v = [&](int i) {
        return place(raw[i].x, raw[i].y, raw[i].z,
                     0.f, 0.f, 0.f, -1.f, origin, s);
    };

    // Upper 4 faces (around top apex v2):
    emit_tri(scene, v(2), v(4), v(0), reflectance, face_id);
    emit_tri(scene, v(2), v(1), v(4), reflectance, face_id);
    emit_tri(scene, v(2), v(5), v(1), reflectance, face_id);
    emit_tri(scene, v(2), v(0), v(5), reflectance, face_id);
    // Lower 4 faces (around bottom apex v3):
    emit_tri(scene, v(3), v(0), v(4), reflectance, face_id);
    emit_tri(scene, v(3), v(4), v(1), reflectance, face_id);
    emit_tri(scene, v(3), v(1), v(5), reflectance, face_id);
    emit_tri(scene, v(3), v(5), v(0), reflectance, face_id);
}

// ===========================================================================
// Dodecahedron  (20 vertices, 12 pentagonal faces)
//
// Canonical Cartesian coordinates (edge length = 2/φ ≈ 1.2360):
//   (±1, ±1, ±1)             ← 8 cube-corner vertices
//   (0, ±1/φ, ±φ)            ← 4 vertices
//   (±1/φ, 0, ±φ)            ← 4 vertices  [xz-plane]
//   (±φ, ±1/φ, 0)            ← 4 vertices  [xy-plane]
// where φ = (1+√5)/2.
// Minimum y = −φ  (vertices 10, 11).
//
// Face list verified: each pentagon has 5 mutual edges of length 2/φ.
// ===========================================================================
void addDodecahedron(Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id)
{
    const float phi  = (1.f + std::sqrt(5.f)) * 0.5f;
    const float ip   = 1.f / phi;
    const float s    = scale / (2.f * ip);
    const float ymin = -phi;

    struct V { float x, y, z; };
    const V raw[20] = {
        { 1.f,  1.f,  1.f},  //  0
        { 1.f,  1.f, -1.f},  //  1
        { 1.f, -1.f,  1.f},  //  2
        { 1.f, -1.f, -1.f},  //  3
        {-1.f,  1.f,  1.f},  //  4
        {-1.f,  1.f, -1.f},  //  5
        {-1.f, -1.f,  1.f},  //  6
        {-1.f, -1.f, -1.f},  //  7
        { 0.f,  phi,  ip },  //  8
        { 0.f,  phi, -ip },  //  9
        { 0.f, -phi,  ip },  // 10
        { 0.f, -phi, -ip },  // 11
        { ip,  0.f,  phi},   // 12
        {-ip,  0.f,  phi},   // 13
        { ip,  0.f, -phi},   // 14
        {-ip,  0.f, -phi},   // 15
        { phi,  ip,  0.f},   // 16
        { phi, -ip,  0.f},   // 17
        {-phi,  ip,  0.f},   // 18
        {-phi, -ip,  0.f},   // 19
    };

    auto v = [&](int i) {
        return place(raw[i].x, raw[i].y, raw[i].z,
                     0.f, 0.f, 0.f, ymin, origin, s);
    };

    auto penta = [&](int a, int b, int c, int d, int e) {
        emit_tri(scene, v(a), v(b), v(c), reflectance, face_id);
        emit_tri(scene, v(a), v(c), v(d), reflectance, face_id);
        emit_tri(scene, v(a), v(d), v(e), reflectance, face_id);
    };

    // 12 faces (CCW from outside):
    penta( 0, 16,  1,  9,  8);  //  0
    penta( 0,  8,  4, 13, 12);  //  1
    penta( 9,  5, 18,  4,  8);  //  2
    penta( 9,  1, 14, 15,  5);  //  3
    penta( 0, 12,  2, 17, 16);  //  4
    penta( 1, 16, 17,  3, 14);  //  5
    penta( 4, 18, 19,  6, 13);  //  6
    penta( 5, 15,  7, 19, 18);  //  7
    penta( 2, 10, 11,  3, 17);  //  8
    penta(12, 13,  6, 10,  2);  //  9
    penta( 3, 11,  7, 15, 14);  // 10
    penta( 6, 19,  7, 11, 10);  // 11
}

// ===========================================================================
// Icosahedron  (12 vertices, 20 triangular faces)
//
// Canonical Cartesian coordinates (edge length = 2):
//   (0, ±1, ±φ) and cyclic permutations
// where φ = (1+√5)/2.
// Minimum y = −φ  (vertices 10, 11).
//
// Face list: authoritative 20-face winding from
// https://en.wikipedia.org/wiki/Regular_icosahedron\#Cartesian_coordinates
// ===========================================================================
void addIcosahedron(Scene& scene, Vec3 origin, float scale,
                    Vec3 reflectance, int face_id)
{
    const float phi  = (1.f + std::sqrt(5.f)) * 0.5f;
    const float s    = scale * 0.5f;   // canonical edge = 2
    const float ymin = -phi;

    struct V { float x, y, z; };
    const V raw[12] = {
        { 0.f,  1.f,  phi},  //  0
        { 0.f, -1.f,  phi},  //  1
        { 0.f,  1.f, -phi},  //  2
        { 0.f, -1.f, -phi},  //  3
        { phi,  0.f,  1.f},  //  4
        { phi,  0.f, -1.f},  //  5
        {-phi,  0.f,  1.f},  //  6
        {-phi,  0.f, -1.f},  //  7
        { 1.f,  phi,  0.f},  //  8
        {-1.f,  phi,  0.f},  //  9
        { 1.f, -phi,  0.f},  // 10
        {-1.f, -phi,  0.f},  // 11
    };

    auto v = [&](int i) {
        return place(raw[i].x, raw[i].y, raw[i].z,
                     0.f, 0.f, 0.f, ymin, origin, s);
    };

    // 20 faces, CCW from outside:
    // Top 5 (around vertex 0, which has max-z):
    emit_tri(scene, v( 0), v( 4), v( 8), reflectance, face_id);
    emit_tri(scene, v( 0), v( 1), v( 4), reflectance, face_id);
    emit_tri(scene, v( 0), v( 6), v( 1), reflectance, face_id);
    emit_tri(scene, v( 0), v( 9), v( 6), reflectance, face_id);
    emit_tri(scene, v( 0), v( 8), v( 9), reflectance, face_id);
    // Upper middle 5:
    emit_tri(scene, v( 8), v( 4), v( 5), reflectance, face_id);
    emit_tri(scene, v( 4), v(10), v( 5), reflectance, face_id);
    emit_tri(scene, v( 4), v( 1), v(10), reflectance, face_id);
    emit_tri(scene, v( 1), v(11), v(10), reflectance, face_id);
    emit_tri(scene, v( 1), v( 6), v(11), reflectance, face_id);
    // Lower middle 5:
    emit_tri(scene, v( 6), v( 7), v(11), reflectance, face_id);
    emit_tri(scene, v( 6), v( 9), v( 7), reflectance, face_id);
    emit_tri(scene, v( 9), v( 2), v( 7), reflectance, face_id);
    emit_tri(scene, v( 9), v( 8), v( 2), reflectance, face_id);
    emit_tri(scene, v( 8), v( 5), v( 2), reflectance, face_id);
    // Bottom 5 (around vertex 3, which has min-z):
    emit_tri(scene, v( 3), v( 2), v( 5), reflectance, face_id);
    emit_tri(scene, v( 3), v( 7), v( 2), reflectance, face_id);
    emit_tri(scene, v( 3), v(11), v( 7), reflectance, face_id);
    emit_tri(scene, v( 3), v(10), v(11), reflectance, face_id);
    emit_tri(scene, v( 3), v( 5), v(10), reflectance, face_id);
}

} // namespace Platonic
