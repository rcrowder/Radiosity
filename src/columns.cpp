#include "columns.h"
#include "platonic.h"
#include "teapot.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

/*
 * Columns scene — see columns.h.
 *
 * Axes: +X is to the camera's right, +Y up, and the camera looks towards -Z.
 *
 * The room is a closed black box.  It gives the dark background, and absorbs
 * light leaving the scene: the hemicube normalises each patch's form factors
 * to sum to 1, so in an open scene that light would wrongly stay in it.
 */

namespace Columns {

// ---- Dimensions ------------------------------------------------------------
static constexpr float ROOM_W = 4.8f;             // X
static constexpr float ROOM_H = 3.2f;             // Y
static constexpr float ROOM_D = 4.0f;             // Z

static constexpr float SLAB_H     = 0.045f;
static constexpr float SHAFT_R    = 0.098f;
static constexpr int   SHAFT_SIDES = 24;
static constexpr int   SHAFT_ROWS  = 4;

static constexpr int   PER_ROW   = 3;
static constexpr int   N_COL     = 2 * PER_ROW;
static constexpr float PITCH_X   = 0.37f;         // between columns in a row
static constexpr float PITCH_Z   = 0.46f;         // between rows
static constexpr float CENTRE_X  = 2.80f;         // more floor on the visible left
static constexpr float FRONT_Z   = 2.50f;

// ---- Mesh density (uniform mesh only) --------------------------------------
static constexpr int FLOOR_DIVS = 48;             // fine enough to show shadows
static constexpr int WALL_DIVS  = 3;              // black: nothing to resolve
static constexpr int SLAB_DIVS  = 3;

// ---- Materials -------------------------------------------------------------
static constexpr Vec3 BLACK {};
static constexpr Vec3 BLUE  {0.02f, 0.10f, 0.62f};
static constexpr Vec3 STONE {0.55f, 0.50f, 0.42f};
static constexpr Vec3 STEEL {0.62f, 0.70f, 0.78f};
static constexpr Vec3 LIGHT_E {1500.f, 1470.f, 1390.f};

// ---- Light: a small square lamp, high up on the camera's right -------------
static constexpr float LIGHT_HALF = 0.14f;
static constexpr Vec3  LIGHT_POS {4.00f, 2.60f, 3.30f};

static const float PI = std::acos(-1.f);

Vec3 columnBase(int slot)
{
    const int col = slot % PER_ROW;
    const int row = slot / PER_ROW;
    return {CENTRE_X + (col - 1) * PITCH_X, 0.f, FRONT_Z - row * PITCH_Z};
}

// ---- Phase 1 ---------------------------------------------------------------

static void addSlab(Scene& scene, Vec3 base, const char* name)
{
    const float x0 = base.x - SLAB_W * 0.5f, x1 = base.x + SLAB_W * 0.5f;
    const float z0 = base.z - SLAB_W * 0.5f, z1 = base.z + SLAB_W * 0.5f;
    const float y0 = base.y,                 y1 = base.y + SLAB_H;
    struct Side { const char* suffix; Vec3 v[4]; };
    const Side sides[] = {
        {"bot", {{x0,y0,z0},{x1,y0,z0},{x1,y0,z1},{x0,y0,z1}}},
        {"top", {{x0,y1,z0},{x0,y1,z1},{x1,y1,z1},{x1,y1,z0}}},
        {"bak", {{x0,y0,z0},{x0,y1,z0},{x1,y1,z0},{x1,y0,z0}}},
        {"frt", {{x1,y0,z1},{x1,y1,z1},{x0,y1,z1},{x0,y0,z1}}},
        {"lft", {{x0,y0,z1},{x0,y1,z1},{x0,y1,z0},{x0,y0,z0}}},
        {"rgt", {{x1,y0,z0},{x1,y1,z0},{x1,y1,z1},{x1,y0,z1}}},
    };
    for (const auto& s : sides) {
        // A slab standing on the floor would share the floor's plane.
        if (y0 <= 0.f && s.v[0].y == s.v[2].y && s.v[0].y == y0) continue;
        char full[64];
        std::snprintf(full, sizeof(full), "%s-%s", name, s.suffix);
        scene.addFace(s.v[0], s.v[1], s.v[2], s.v[3], BLACK, STONE, full, /*is_box=*/true);
        scene.faces.back().divs = SLAB_DIVS;
    }
}

static void addRoom(Scene& scene)
{
    constexpr float W = ROOM_W, H = ROOM_H, D = ROOM_D;
    auto wall = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 d, Vec3 refl, const char* name, int divs) {
        scene.addFace(a, b, c, d, BLACK, refl, name);
        scene.faces.back().divs = divs;
    };
    // Winding matters: normals must point into the room.
    wall({0,0,0},{0,0,D},{W,0,D},{W,0,0}, BLUE,  "Floor",      FLOOR_DIVS);
    wall({0,H,0},{W,H,0},{W,H,D},{0,H,D}, BLACK, "Ceiling",    WALL_DIVS);
    wall({0,0,0},{W,0,0},{W,H,0},{0,H,0}, BLACK, "Back wall",  WALL_DIVS);
    wall({0,0,D},{0,H,D},{W,H,D},{W,0,D}, BLACK, "Front wall", WALL_DIVS);
    wall({0,0,0},{0,H,0},{0,H,D},{0,0,D}, BLACK, "Left wall",  WALL_DIVS);
    wall({W,0,D},{W,H,D},{W,H,0},{W,0,0}, BLACK, "Right wall", WALL_DIVS);
}

static void addLight(Scene& scene)
{
    const Vec3 target{CENTRE_X, TOP_Y * 0.5f, FRONT_Z - PITCH_Z * 0.5f};
    const Vec3 dir = (target - LIGHT_POS).normalized();
    const Vec3 u   = dir.cross({0.f, 1.f, 0.f}).normalized() * LIGHT_HALF;
    const Vec3 v   = dir.cross(u);                 // u x v points along dir
    scene.addFace(LIGHT_POS - u - v, LIGHT_POS + u - v,
                  LIGHT_POS + u + v, LIGHT_POS - u + v, LIGHT_E, BLACK, "Light");
}

void buildScene(Scene& scene)
{
    scene.faces.clear();
    scene.patches.clear();
    scene.box_start = 0;

    addRoom(scene);
    addLight(scene);
    for (int i = 0; i < N_COL; ++i) {
        const Vec3 base = columnBase(i);
        char name[32];
        std::snprintf(name, sizeof(name), "Base%d", i);
        addSlab(scene, base, name);
        std::snprintf(name, sizeof(name), "Cap%d", i);
        addSlab(scene, {base.x, TOP_Y - SLAB_H, base.z}, name);
    }
}

// ---- Phase 2 ---------------------------------------------------------------

// Append a column shaft; each side is a facet.  Returns the next free face_id.
static int addShaft(Scene& scene, Vec3 base, int face_id)
{
    const float y0 = SLAB_H, y1 = TOP_Y - SLAB_H;
    auto rim = [&](int side, float y) -> Vec3 {
        const float a = 2.f * PI * side / SHAFT_SIDES;
        return {base.x + SHAFT_R * std::sin(a), y, base.z + SHAFT_R * std::cos(a)};
    };
    for (int s = 0; s < SHAFT_SIDES; ++s, ++face_id)
        for (int r = 0; r < SHAFT_ROWS; ++r) {
            const float lo = y0 + (y1 - y0) * r / SHAFT_ROWS;
            const float hi = y0 + (y1 - y0) * (r + 1) / SHAFT_ROWS;
            scene.addPatch(rim(s, lo), rim(s + 1, lo), rim(s + 1, hi), rim(s, hi),
                           BLACK, STONE, face_id);
        }
    return face_id;
}

// Rotate v by the rotation that takes unit vector `from` to -Y, then by `yaw`
// radians about the vertical.
static Vec3 pose(Vec3 v, Vec3 from, float yaw)
{
    const Vec3  down{0.f, -1.f, 0.f};
    const Vec3  axis = from.cross(down);           // length = sin(angle)
    const float c    = from.dot(down);
    if (axis.length() > 1e-6f)                     // Rodrigues' formula
        v = v * c + axis.cross(v) + axis * (axis.dot(v) / (1.f + c));
    const float cy = std::cos(yaw), sy = std::sin(yaw);
    return {cy * v.x + sy * v.z, v.y, cy * v.z - sy * v.x};
}

using AddSolid = void (*)(Scene&, Vec3, float, Vec3, int);

// Append a solid turned so that its `down` direction points at the slab, with
// its lowest point at base.y.  Returns the next free face_id.
static int addPosedSolid(Scene& scene, AddSolid add, float edge, Vec3 down,
                         float yaw, Vec3 base, int face_id)
{
    Scene solid;
    add(solid, {}, edge, STEEL, 0);

    Vec3 lo = solid.patches[0].verts[0], hi = lo;
    for (const auto& p : solid.patches)
        for (const auto& v : p.verts) {
            lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
            hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
        }
    // The tetrahedron stands on its base over the origin; the others are
    // centrally symmetric, so their bounding-box centre is their centroid.
    const bool symmetric = add != Platonic::addTetrahedron;
    const Vec3 centre    = symmetric ? (lo + hi) * 0.5f : Vec3{};
    const Vec3 from      = down.normalized();

    float lowest = 1e9f;
    for (const auto& p : solid.patches)
        for (const auto& v : p.verts)
            lowest = std::min(lowest, pose(v - centre, from, yaw).y);
    const Vec3 shift{base.x, base.y - lowest, base.z};

    // Consecutive triangles with the same normal belong to one flat facet.
    constexpr float SAME_FACET = 0.999f;
    for (std::size_t i = 0; i < solid.patches.size(); ++i) {
        const Patch& p = solid.patches[i];
        if (i > 0 && p.normal.dot(solid.patches[i - 1].normal) < SAME_FACET) ++face_id;
        auto place = [&](int k) { return pose(p.verts[k] - centre, from, yaw) + shift; };
        scene.addPatch(place(0), place(1), place(2), place(3), BLACK, STEEL, face_id);
    }
    return face_id + 1;
}

// Append the teapot, turned half way round so its spout points left.
static void addTeapot(Scene& scene, Vec3 base, int face_id)
{
    constexpr float SCALE = 0.044f;
    Scene teapot;
    Teapot::addToScene(teapot, {}, SCALE, STEEL, 6, true, face_id);
    auto turn = [&](const Vec3& v) { return Vec3{base.x - v.x, base.y + v.y, base.z - v.z}; };
    for (const auto& p : teapot.patches)
        scene.addPatch(turn(p.verts[0]), turn(p.verts[1]), turn(p.verts[2]), turn(p.verts[3]),
                       BLACK, STEEL, face_id);
}

void addObjects(Scene& scene)
{
    int id = static_cast<int>(scene.faces.size());
    for (int i = 0; i < N_COL; ++i)
        id = addShaft(scene, columnBase(i), id);

    const float phi = (1.f + std::sqrt(5.f)) * 0.5f;
    const Vec3  corner{1.f, 1.f, 1.f};             // a cube / dodecahedron vertex
    const Vec3  flat{0.f, -1.f, 0.f};              // keep the solid's own pose
    const Vec3  ico_vertex{0.f, -1.f, phi};

    struct Item { AddSolid add; float edge; Vec3 down; float yaw_deg; };
    const Item items[N_COL] = {
        {Platonic::addCube,         0.125f, corner,      20.f},
        {Platonic::addTetrahedron,  0.190f, flat,        10.f},
        {Platonic::addOctahedron,   0.155f, flat,        25.f},
        {Platonic::addDodecahedron, 0.078f, corner,      15.f},
        {nullptr,                   0.f,    flat,         0.f},   // teapot
        {Platonic::addIcosahedron,  0.120f, ico_vertex,  10.f},
    };
    for (int i = 0; i < N_COL; ++i) {
        const Vec3 b = columnBase(i);
        const Vec3 base{b.x, TOP_Y, b.z};
        const Item& it = items[i];
        if (it.add)
            id = addPosedSolid(scene, it.add, it.edge, it.down, it.yaw_deg * PI / 180.f, base, id);
        else
            addTeapot(scene, base, id++);
    }

    // Nothing here is coplanar with the room, so opt out of the renderer's
    // polygon offset for boxes: it pulls edge-on shaft facets through the slabs.
    scene.box_start = static_cast<int>(scene.patches.size());
}

// ---- Camera ----------------------------------------------------------------

Camera getCamera()
{
    // High and to the right of the group, looking down at it.
    Camera c;
    c.ex = 3.30f;     c.ey = 1.36f;   c.ez = 3.85f;
    c.tx = CENTRE_X;  c.ty = 0.30f;   c.tz = FRONT_Z - PITCH_Z * 0.5f;
    c.ux = 0.f;       c.uy = 1.f;     c.uz = 0.f;
    c.fov_deg = 36.f;
    return c;
}

} // namespace Columns
