#include "plate_scene.h"
#include "marble.h"
#include "platonic.h"
#include "teapot.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace PlateScene {

using Triangles = std::vector<std::array<Vec3, 3>>;

// ---- Columns ---------------------------------------------------------------
static constexpr int   PER_ROW  = 3;
static constexpr int   N_COL    = 6;
static constexpr float PITCH_X  = 1.4555f;
static constexpr float PITCH_Z  = 1.5610f;
static constexpr float HEIGHT[] = {1.9498f, 2.6616f};   // front row, back row
static constexpr float BASE_H   = 0.2706f;
static constexpr float CAP_H    = 0.1862f;
static constexpr float SHAFT_R  = 0.47f;
static constexpr int   RIBS       = 28;
static constexpr int   RIB_SIDES  = 10;

// ---- Floor: stops in a straight edge behind the columns --------------------
static constexpr float FLOOR_BACK  = -6.0f;
static constexpr float FLOOR_FRONT = 20.f;
static constexpr float FLOOR_HALF  = 30.f;

static Vec3 columnBase(int slot)
{
    return {(slot % PER_ROW - 1) * PITCH_X, 0.f, -(slot / PER_ROW) * PITCH_Z};
}
Vec3 baseTop(int slot) { return columnBase(slot) + Vec3{0.f, BASE_H, 0.f}; }
Vec3 capTop(int slot)  { return columnBase(slot) + Vec3{0.f, HEIGHT[slot / PER_ROW], 0.f}; }

// ---- Objects ---------------------------------------------------------------

struct Rotation { Vec3 row[3]; };

static Vec3 operator*(const Rotation& r, const Vec3& v)
{
    return {r.row[0].dot(v), r.row[1].dot(v), r.row[2].dot(v)};
}

static Rotation yaw(float degrees)
{
    const float a = degrees * std::acos(-1.f) / 180.f;
    return {{{std::cos(a), 0.f, std::sin(a)}, {0.f, 1.f, 0.f}, {-std::sin(a), 0.f, std::cos(a)}}};
}

// The plate's teapot is coarse: 16 flat sides around the body.
static constexpr int TEAPOT_AROUND = 4;
static constexpr int TEAPOT_ALONG  = 4;

using AddSolid = void (*)(Scene&, Vec3, float, Vec3, int);

struct Pose {
    AddSolid add;                                  // nullptr = teapot
    float    size;                                 // edge length, or teapot scale
    Rotation turn;
    float    dx, dz, lift;                         // offset from the cap's centre
};

static const Pose& pose(int slot)
{
    static const Pose poses[N_COL] = {
        {Platonic::addCube, 0.5992f,
         {{{-0.3443f, 0.4426f, -0.8280f}, {0.5937f, -0.5805f, -0.5572f}, {-0.7273f, -0.6834f, -0.0629f}}},
         -0.021f, -0.047f, 0.f},
        // The plate shows a thin dark gap under the tetrahedron: it hovers.
        {Platonic::addTetrahedron, 0.9192f, yaw(-71.9f), -0.018f, -0.036f, 0.035f},
        {Platonic::addOctahedron, 0.7724f,
         {{{-0.6933f, 0.0135f, -0.7205f}, {0.0053f, -0.9997f, -0.0238f}, {-0.7206f, -0.0203f, 0.6930f}}},
         -0.024f, -0.147f, 0.f},
        {Platonic::addDodecahedron, 0.4053f,
         {{{-0.5097f, -0.2916f, 0.8095f}, {-0.3227f, -0.8073f, -0.4940f}, {0.7976f, -0.5130f, 0.3174f}}},
         -0.045f, -0.089f, 0.f},
        {nullptr, 0.506f, yaw(238.8f), -0.025f, -0.109f, 0.f},
        {Platonic::addIcosahedron, 0.6085f,
         {{{-0.8059f, 0.5094f, 0.3017f}, {-0.3329f, -0.8113f, 0.4805f}, {0.4896f, 0.2868f, 0.8234f}}},
         -0.014f, -0.065f, 0.f},
    };
    return poses[slot];
}

// Mean of the distinct corners, which is the centroid of a regular solid.
static Vec3 centroid(const Scene& solid)
{
    std::vector<Vec3> corners;
    for (const auto& p : solid.patches)
        for (const auto& v : p.verts)
            if (std::none_of(corners.begin(), corners.end(),
                             [&](const Vec3& c) { return (c - v).length() < 1e-4f; }))
                corners.push_back(v);
    Vec3 sum;
    for (const auto& c : corners) sum += c;
    return sum * (1.f / corners.size());
}

Triangles objectTriangles(int slot)
{
    const Pose& pz = pose(slot);
    Triangles out;
    if (pz.add) {
        Scene mesh;
        pz.add(mesh, {}, pz.size, {}, 0);
        const Vec3 centre = centroid(mesh);
        for (const auto& p : mesh.patches)
            out.push_back({p.verts[0] - centre, p.verts[1] - centre, p.verts[2] - centre});
    } else {
        out = Teapot::tessellate(TEAPOT_AROUND, TEAPOT_ALONG);
        for (auto& t : out)
            for (auto& v : t) v = v * pz.size;
    }

    float lowest = std::numeric_limits<float>::infinity();
    for (auto& t : out)
        for (auto& v : t) {
            v      = pz.turn * v;
            lowest = std::min(lowest, v.y);
        }
    const Vec3 shift = capTop(slot) + Vec3{pz.dx, pz.lift - lowest, pz.dz};
    for (auto& t : out)
        for (auto& v : t) v += shift;
    return out;
}

// ---- World -----------------------------------------------------------------

static void addQuad(RayTrace::World& w, Vec3 a, Vec3 b, Vec3 c, Vec3 d, int material)
{
    w.addTriangle(a, b, c, material);
    w.addTriangle(a, c, d, material);
}

// A 1×1 slab of the given thickness, standing on `bottom`.
static void addSlab(RayTrace::World& w, Vec3 bottom, float thickness, int material)
{
    const float x0 = bottom.x - .5f, x1 = bottom.x + .5f, z0 = bottom.z - .5f, z1 = bottom.z + .5f;
    const float y0 = bottom.y, y1 = bottom.y + thickness;
    addQuad(w, {x0,y0,z0}, {x1,y0,z0}, {x1,y0,z1}, {x0,y0,z1}, material);
    addQuad(w, {x0,y1,z0}, {x0,y1,z1}, {x1,y1,z1}, {x1,y1,z0}, material);
    addQuad(w, {x0,y0,z0}, {x0,y1,z0}, {x1,y1,z0}, {x1,y0,z0}, material);
    addQuad(w, {x1,y0,z1}, {x1,y1,z1}, {x0,y1,z1}, {x0,y0,z1}, material);
    addQuad(w, {x0,y0,z1}, {x0,y1,z1}, {x0,y1,z0}, {x0,y0,z0}, material);
    addQuad(w, {x1,y0,z0}, {x1,y1,z0}, {x1,y1,z1}, {x1,y0,z1}, material);
}

// The shaft is a ring of touching half-round ribs, like a bundle of reeds.
float shaftRadius(float angle)
{
    const float step = 2.f * std::acos(-1.f) / RIBS;
    const float off  = std::remainder(angle, step);          // from the nearest rib's middle
    // A circle of radius r centred at distance c from the axis, just touching
    // its neighbours, with its outermost point at SHAFT_R.
    const float k = std::sin(step * 0.5f);
    const float c = SHAFT_R / (1.f + k), r = c * k;
    const float side = c * std::sin(off);
    return c * std::cos(off) + std::sqrt(std::max(0.f, r * r - side * side));
}

static void addShaft(RayTrace::World& w, Vec3 base, float y0, float y1, int material)
{
    auto rim = [&](int side, float y) -> Vec3 {
        const float a = 2.f * std::acos(-1.f) * side / (RIBS * RIB_SIDES);
        const float r = shaftRadius(a);
        return {base.x + r * std::sin(a), y, base.z + r * std::cos(a)};
    };
    for (int s = 0; s < RIBS * RIB_SIDES; ++s)
        addQuad(w, rim(s, y0), rim(s + 1, y0), rim(s + 1, y1), rim(s, y1), material);
}

RayTrace::World buildWorld()
{
    RayTrace::World w;
    // Colours are linear, matched to samples taken from the plate.
    RayTrace::Material marble;
    marble.texture = Marble::colour;
    marble.relief  = Marble::height;
    const int stone = w.addMaterial(marble);
    RayTrace::Material blue;
    blue.diffuse = {0.004f, 0.058f, 0.150f};
    blue.reflect = {0.f, 0.42f, 1.70f};            // over 1: the plate's reflections are that blue
    blue.glow    = {0.005f, 0.010f, 0.036f};       // its shadows are purple, not black
    const int floor = w.addMaterial(blue);
    const int metal = w.addMaterial({{0.21f, 0.29f, 0.32f}, {0.52f, 0.41f, 0.33f}, true,
                                      {0.78f, 0.74f, 0.64f}, 12.f});

    w.key        = {{22.05f, 43.30f, 27.12f}, {1.15f, 1.12f, 1.05f}};
    w.background = {0.017f, 0.010f, 0.009f};
    w.ambient    = {0.012f, 0.012f, 0.014f};
    // The plate's solids are warmer on the right, though the stone is not, so
    // this fill lights the metal only.
    w.fills = {{Vec3{0.95f, 0.25f, 0.20f}.normalized(), {0.38f, 0.12f, 0.f}}};

    addQuad(w, {-FLOOR_HALF, 0.f, FLOOR_BACK}, {-FLOOR_HALF, 0.f, FLOOR_FRONT},
               { FLOOR_HALF, 0.f, FLOOR_FRONT}, { FLOOR_HALF, 0.f, FLOOR_BACK}, floor);
    for (int i = 0; i < N_COL; ++i) {
        const Vec3  base   = columnBase(i);
        const float cap_y0 = capTop(i).y - CAP_H;
        addSlab(w, base, BASE_H, stone);
        addShaft(w, base, BASE_H, cap_y0, stone);
        addSlab(w, {base.x, cap_y0, base.z}, CAP_H, stone);
        for (const auto& t : objectTriangles(i)) w.addTriangle(t[0], t[1], t[2], metal);
    }
    w.build();
    return w;
}

RayTrace::Camera camera()
{
    constexpr float FOCAL = 3.80403f, ASPECT = 0.95042f;
    return {{2.6492f, 5.9104f, 8.2338f}, {-0.26152f, -0.42337f, -0.86739f},
            {-0.07619f, 0.90492f, -0.41871f}, 1.f / FOCAL, 1.f / (FOCAL * ASPECT)};
}

} // namespace PlateScene
