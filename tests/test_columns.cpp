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

static void test_objects_have_own_face_ids()
{
    std::printf("\n[Each object has its own face_id]\n");
    Scene scene;
    Columns::buildScene(scene);
    Columns::addObjects(scene);
    std::map<int, std::size_t> count;
    for (const auto& p : scene.patches) ++count[p.face_id];

    const int base = static_cast<int>(scene.faces.size());
    const std::size_t expected[] = {4, 12, 8, 36, 20};
    CHECK(count.size() == 6, "object count");
    for (int i = 0; i < 5; ++i)
        CHECK(count[base + i] == expected[i], "solid");
    CHECK(count[base + 5] > 1000, "teapot");
}

int main()
{
    test_solids_face_outwards();
    test_teapot_faces_outwards();
    test_room_faces_inwards();
    test_objects_have_own_face_ids();
    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
