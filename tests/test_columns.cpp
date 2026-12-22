// Geometry tests for the Columns scene and the Platonic solids.
//
// The solver and hemicube rely on patch normals, so room surfaces must face
// into the room and object surfaces must face away from the object.
//
// Compile & run:  make test   (no GL dependency)

#include "scene.h"
#include "columns.h"
#include "platonic.h"
#include "teapot.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

static int g_pass = 0, g_fail = 0;

#define CHECK(cond, what) \
    do { \
        if (cond) { ++g_pass; } \
        else { ++g_fail; \
               std::printf("  FAIL  %s:%d  %s  [%s]\n", \
                           __FILE__, __LINE__, #cond, (what)); } \
    } while (0)

static float dot3(Vec3 a, Vec3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }

// Signed volume by the divergence theorem: positive when normals face outwards.
static float signedVolume(const std::vector<Patch>& patches)
{
    float volume = 0.f;
    for (const auto& p : patches)
        volume += dot3(p.verts[0], p.verts[1].cross(p.verts[2])) / 6.f;
    return volume;
}

static void test_solids_face_outwards()
{
    std::printf("\n[Platonic solids face outwards]\n");
    using AddFn = void (*)(Scene&, Vec3, float, Vec3, int);
    struct Case { const char* name; AddFn add; std::size_t tris; float volume; };
    // Volumes for unit edge length.
    const Case cases[] = {
        {"tetrahedron",  Platonic::addTetrahedron,   4, 0.11785f},
        {"cube",         Platonic::addCube,         12, 1.00000f},
        {"octahedron",   Platonic::addOctahedron,    8, 0.47140f},
        {"dodecahedron", Platonic::addDodecahedron, 36, 7.66312f},
        {"icosahedron",  Platonic::addIcosahedron,  20, 2.18169f},
    };
    for (const auto& c : cases) {
        Scene scene;
        c.add(scene, {0, 0, 0}, 1.f, {}, 0);
        CHECK(scene.patches.size() == c.tris, c.name);

        Vec3 centre{};
        for (const auto& p : scene.patches)
            centre = centre + p.center * (1.f / scene.patches.size());
        for (const auto& p : scene.patches)
            CHECK(dot3(p.center - centre, p.normal) > 0.f, c.name);

        CHECK(std::abs(signedVolume(scene.patches) - c.volume) < 1e-3f * c.volume + 1e-4f,
              c.name);
    }
}

static void test_teapot_faces_outwards()
{
    std::printf("\n[Teapot faces outwards]\n");
    Scene scene;
    Teapot::addToScene(scene, {0, 0, 0}, 1.f, {});
    CHECK(signedVolume(scene.patches) > 0.f, "teapot");
}

static void test_room_faces_inwards()
{
    std::printf("\n[Columns room faces inwards]\n");
    Scene scene;
    Columns::buildScene(scene);
    Vec3 lo{1e9f, 1e9f, 1e9f}, hi{-1e9f, -1e9f, -1e9f};
    for (const auto& f : scene.faces)
        for (const auto& v : f.verts) {
            lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
            hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
        }
    const Vec3 centre = (lo + hi) * 0.5f;
    for (const auto& f : scene.faces)
        if (!f.is_box)
            CHECK(dot3(centre - f.verts[0], f.normal) > 0.f, f.name.c_str());

    // A camera outside this closed room would only see the back of a wall.
    const auto cam = Columns::getCamera();
    CHECK(cam.ex > lo.x && cam.ex < hi.x, "camera x");
    CHECK(cam.ey > lo.y && cam.ey < hi.y, "camera y");
    CHECK(cam.ez > lo.z && cam.ez < hi.z, "camera z");
}

// One pedestal's worth of geometry: patches nearest that column's axis.
static std::vector<Patch> patchesAt(const Scene& scene, std::size_t first, Vec3 axis)
{
    std::vector<Patch> found;
    for (std::size_t i = first; i < scene.patches.size(); ++i) {
        const Patch& p = scene.patches[i];
        if (std::abs(p.center.x - axis.x) < Columns::SLAB_W * 0.65f &&
            std::abs(p.center.z - axis.z) < Columns::SLAB_W * 0.65f)
            found.push_back(p);
    }
    return found;
}

static void test_two_rows_of_three()
{
    std::printf("\n[Columns stand in two rows of three]\n");
    // Slots 0-2 are the front row (nearest the camera), 3-5 the back row,
    // each listed from left to right as the camera sees them.
    const auto cam = Columns::getCamera();
    const Vec3 view{cam.tx - cam.ex, 0.f, cam.tz - cam.ez};
    const Vec3 right = view.cross({0, 1, 0});
    for (int row = 0; row < 2; ++row)
        for (int i = 0; i < 2; ++i) {
            const Vec3 step = Columns::columnBase(row*3 + i + 1) - Columns::columnBase(row*3 + i);
            CHECK(dot3(step, right) > 0.f, "left to right");
            CHECK(step.length() > Columns::SLAB_W, "slabs do not touch");
        }
    for (int i = 0; i < 3; ++i) {
        const Vec3 back = Columns::columnBase(i + 3) - Columns::columnBase(i);
        CHECK(dot3(back, view) > 0.f, "back row is further away");
        CHECK(back.length() > Columns::SLAB_W, "rows do not touch");
    }
}

static void test_objects_rest_on_slabs()
{
    std::printf("\n[Objects rest on their slabs, facing outwards]\n");
    Scene scene;
    Columns::buildScene(scene);
    Columns::addObjects(scene);

    // Cover order: cube, tetrahedron, octahedron / dodecahedron, teapot, icosahedron.
    const std::size_t tris[] = {12, 4, 8, 36, 0, 20};
    for (int slot = 0; slot < 6; ++slot) {
        const Vec3 base = Columns::columnBase(slot);
        std::vector<Patch> object, shaft;
        for (const auto& p : patchesAt(scene, 0, base))
            (p.center.y > Columns::TOP_Y - 1e-3f ? object : shaft).push_back(p);

        if (tris[slot]) CHECK(object.size() == tris[slot], "triangle count");
        else            CHECK(object.size() > 1000, "teapot");
        CHECK(signedVolume(object) > 0.f, "object faces outwards");

        float lowest = 1e9f, reach = 0.f;
        for (const auto& p : object)
            for (const auto& v : p.verts) {
                lowest = std::min(lowest, v.y);
                reach  = std::max({reach, std::abs(v.x - base.x), std::abs(v.z - base.z)});
            }
        CHECK(std::abs(lowest - Columns::TOP_Y) < 2e-3f, "rests on slab");
        CHECK(reach < Columns::SLAB_W * 0.65f, "does not overhang far");

        CHECK(!shaft.empty(), "has a shaft");
        for (const auto& p : shaft)
            CHECK(dot3(p.center - Vec3{base.x, p.center.y, base.z}, p.normal) > 0.f, "shaft");
    }
}

static void test_cube_balances_on_corner()
{
    std::printf("\n[Cube balances on one corner]\n");
    Scene scene;
    Columns::addObjects(scene);
    int touching = 0;
    std::vector<Vec3> seen;
    for (const auto& p : patchesAt(scene, 0, Columns::columnBase(0)))
        for (const auto& v : p.verts) {
            if (p.center.y < Columns::TOP_Y || v.y > Columns::TOP_Y + 1e-3f) continue;
            const bool known = std::any_of(seen.begin(), seen.end(),
                [&](const Vec3& s) { return (s - v).length() < 1e-4f; });
            if (!known) { seen.push_back(v); ++touching; }
        }
    CHECK(touching == 1, "contact points");
}

// Smoothing blends all patches that share a face_id, so every flat facet of a
// solid or shaft needs its own id or its shading bleeds into its neighbours.
static void test_facets_have_own_face_ids()
{
    std::printf("\n[Each flat facet has its own face_id]\n");
    Scene scene;
    Columns::buildScene(scene);
    Columns::addObjects(scene);
    const Vec3 teapot = Columns::columnBase(4);
    std::map<int, Vec3> normal_of;
    for (const auto& p : scene.patches) {
        CHECK(p.face_id >= static_cast<int>(scene.faces.size()), "clashes with a room face");
        const bool is_teapot = p.center.y > Columns::TOP_Y &&
                               std::abs(p.center.x - teapot.x) < Columns::SLAB_W * 0.65f &&
                               std::abs(p.center.z - teapot.z) < Columns::SLAB_W * 0.65f;
        if (is_teapot) continue;
        const auto it = normal_of.emplace(p.face_id, p.normal).first;
        CHECK(dot3(it->second, p.normal) > 0.999f, "facet");
    }
    // 6 shafts x 24 sides, plus 6 + 4 + 8 + 12 + 20 solid facets.
    CHECK(normal_of.size() == 6 * 24 + 50, "facet count");
}

static void test_face_mesh_override()
{
    std::printf("\n[Face::divs overrides the uniform grid]\n");
    Scene scene;
    scene.addFace({0,0,0}, {0,0,1}, {1,0,1}, {1,0,0}, {}, {}, "fine");
    scene.addFace({0,0,0}, {0,0,1}, {1,0,1}, {1,0,0}, {}, {}, "default");
    scene.faces[0].divs = 7;
    scene.meshUniform(3, 2);
    CHECK(scene.patches.size() == 7*7 + 3*3, "patch count");
}

int main()
{
    test_solids_face_outwards();
    test_teapot_faces_outwards();
    test_room_faces_inwards();
    test_two_rows_of_three();
    test_objects_rest_on_slabs();
    test_cube_balances_on_corner();
    test_facets_have_own_face_ids();
    test_face_mesh_override();
    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
