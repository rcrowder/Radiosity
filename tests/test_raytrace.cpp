// Tests for the ray tracer and the "six platonic solids" scene.
//
// Compile & run:  make test   (no GL dependency)

#include "marble.h"
#include "noise.h"
#include "plate_scene.h"
#include "raytrace.h"
#include "teapot.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

static int g_pass = 0, g_fail = 0;

#define CHECK(cond) \
    do { \
        if (cond) { ++g_pass; } \
        else { ++g_fail; \
               std::printf("  FAIL  %s:%d  %s\n", __FILE__, __LINE__, #cond); } \
    } while (0)

using namespace RayTrace;

static bool near(float a, float b, float eps = 1e-4f) { return std::abs(a - b) <= eps; }

static void addQuad(World& w, Vec3 a, Vec3 b, Vec3 c, Vec3 d, int m)
{
    w.addTriangle(a, b, c, m);
    w.addTriangle(a, c, d, m);
}

static void test_tree_matches_brute_force()
{
    std::printf("\n[Bounding-box tree finds the same hits as brute force]\n");
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> u(-1.f, 1.f);
    auto point = [&] { return Vec3{u(rng), u(rng), u(rng)}; };
    World tree, brute;
    const int m = tree.addMaterial({});
    brute.addMaterial({});
    for (int i = 0; i < 400; ++i) {
        const Vec3 a = point(), b = a + point() * 0.2f, c = a + point() * 0.2f;
        tree.addTriangle(a, b, c, m);
        brute.addTriangle(a, b, c, m);
    }
    tree.build();                                  // `brute` stays unbuilt
    int hits = 0;
    for (int i = 0; i < 2000; ++i) {
        const Vec3 from = point() * 3.f;
        const Ray ray{from, (point() - from).normalized()};   // aimed at the cloud
        const Hit a = tree.intersect(ray), b = brute.intersect(ray);
        CHECK(a.triangle == b.triangle && (a.triangle < 0 || near(a.t, b.t)));
        CHECK(tree.occluded(ray, 1.5f) == (b.triangle >= 0 && b.t < 1.5f));
        hits += a.triangle >= 0;
    }
    CHECK(hits > 100);
}

static void test_shadow_and_diffuse()
{
    std::printf("\n[Diffuse light and hard shadows]\n");
    World w;
    const int white = w.addMaterial({{1, 1, 1}, {}, false});
    addQuad(w, {-5,0,-5}, {-5,0,5}, {5,0,5}, {5,0,-5}, white);
    addQuad(w, {-1,2,-1}, {-1,2,1}, {1,2,1}, {1,2,-1}, white);
    w.key = {{0, 10, 0}, {1, 1, 1}};
    w.build();
    CHECK(near(w.trace({{4, 1, 0}, {0, -1, 0}}).x, 10.f / std::sqrt(116.f), 1e-3f));
    CHECK(near(w.trace({{0, 1, 0}, {0, -1, 0}}).x, 0.f));   // below the blocker
}

static void test_specular_highlight()
{
    std::printf("\n[Highlights peak where the view mirrors the lamp]\n");
    World w;
    Material shiny;
    shiny.specular  = {1, 1, 1};
    shiny.shininess = 20.f;
    const int m = w.addMaterial(shiny);
    addQuad(w, {-9,0,-9}, {-9,0,9}, {9,0,9}, {9,0,-9}, m);
    w.key = {{-4, 4, 0}, {1, 1, 1}};
    w.build();
    auto seen = [&](Vec3 at) { return w.trace({{4, 4, 0}, (at - Vec3{4, 4, 0}).normalized()}).x; };
    CHECK(near(seen({0, 0, 0}), 1.f, 1e-3f));      // midway between lamp and eye
    CHECK(seen({0, 0, 4}) < 0.7f);
}

static void test_mirror_reflects_tinted()
{
    std::printf("\n[Mirrors reflect with their tint, and bounces stop]\n");
    World w;
    const int mirror = w.addMaterial({{}, {0.5f, 0.25f, 0.f}, false});
    addQuad(w, {-5,0,-5}, {-5,0,5}, {5,0,5}, {5,0,-5}, mirror);
    w.background = {1, 1, 1};
    w.build();
    const Vec3 c = w.trace({{0, 1, 0}, Vec3{1, -1, 0}.normalized()});
    CHECK(near(c.x, 0.5f) && near(c.y, 0.25f) && near(c.z, 0.f));

    // Two facing perfect mirrors must terminate.
    World hall;
    const int perfect = hall.addMaterial({{}, {1, 1, 1}, false});
    addQuad(hall, {-5,0,-5}, {-5,0,5}, {5,0,5}, {5,0,-5}, perfect);
    addQuad(hall, {-5,1,-5}, {-5,1,5}, {5,1,5}, {5,1,-5}, perfect);
    hall.build();
    CHECK(std::isfinite(hall.trace({{0, .5f, 0}, {0, 1, 0}}).x));
}

static void test_image_orientation()
{
    std::printf("\n[Image rows run top to bottom, left to right]\n");
    World w;
    const int m = w.addMaterial({{}, {1, 1, 1}, false});
    // A mirror filling the upper right quarter of the view, reflecting white.
    addQuad(w, {0,0,-1}, {9,0,-1}, {9,9,-1}, {0,9,-1}, m);
    w.build();
    Camera cam{{0, 0, 0}, {0, 0, -1}, {0, 1, 0}, 1.f, 1.f};
    const auto blank = render(w, cam, 8, 8, 1, 2);
    CHECK(blank.size() == 8 * 8 * 3);
    CHECK(*std::max_element(blank.begin(), blank.end()) == 0);

    World lit;
    const int d = lit.addMaterial({{1, 1, 1}, {}, false});
    addQuad(lit, {0,0,-1}, {9,0,-1}, {9,9,-1}, {0,9,-1}, d);
    lit.key = {{0, 0, 5}, {1, 1, 1}};
    lit.build();
    const auto img = render(lit, cam, 8, 8, 1, 2);
    CHECK(img[(0 * 8 + 7) * 3] > 0);               // top right
    CHECK(img[(0 * 8 + 0) * 3] == 0);              // top left
    CHECK(img[(7 * 8 + 7) * 3] == 0);              // bottom right
}

// Where the camera sees a point, on a 1000x1000 image.
static Vec2 project(const Camera& c, Vec3 p)
{
    const Vec3 right = c.forward.cross(c.up).normalized();
    const Vec3 d = p - c.eye;
    const float z = d.dot(c.forward);
    return {500.f + 500.f * d.dot(right) / (z * c.tan_half_x),
            500.f - 500.f * d.dot(c.up) / (z * c.tan_half_y)};
}

static void test_scene_matches_plate()
{
    std::printf("\n[Scene lines up with the printed plate]\n");
    // Slab corners measured on the book's plate, scaled to 1000x1000.
    struct Mark { int slot; bool cap; float sx, sz; Vec2 px; };
    const Mark marks[] = {
        {0, true,  -1, 1, { 69, 499}}, {0, false,  1, 1, {283, 783}},
        {1, true,   1, 1, {540, 538}}, {1, false, -1, 1, {365, 794}},
        {2, true,  -1, 1, {632, 544}}, {2, false,  1, 1, {845, 856}},
        {3, true,   1,-1, {406, 236}}, {4, true,  -1, 1, {425, 292}},
        {5, true,  -1, 1, {691, 302}}, {5, false,  1,-1, {891, 612}},
    };
    const Camera cam = PlateScene::camera();
    for (const auto& m : marks) {
        const Vec3 top = m.cap ? PlateScene::capTop(m.slot) : PlateScene::baseTop(m.slot);
        const Vec2 p = project(cam, top + Vec3{m.sx * 0.5f, 0.f, m.sz * 0.5f});
        CHECK((p - m.px).length() < 10.f);         // 1% of the image
    }
}

static void test_objects_sit_on_caps()
{
    std::printf("\n[Each object sits on its cap]\n");
    for (int slot = 0; slot < 6; ++slot) {
        const auto object = PlateScene::objectTriangles(slot);
        const Vec3 cap = PlateScene::capTop(slot);
        float lowest = 1e9f, volume = 0.f;
        for (const auto& t : object) {
            for (const auto& v : t) {
                lowest = std::min(lowest, v.y - cap.y);
                CHECK(std::abs(v.x - cap.x) < 1.f && std::abs(v.z - cap.z) < 1.f);
            }
            volume += (t[0] - cap).dot((t[1] - cap).cross(t[2] - cap)) / 6.f;
        }
        CHECK(lowest > -1e-3f && lowest < 0.05f);
        CHECK(volume > 0.f);                       // surfaces face outwards
    }
}

static void test_noise()
{
    std::printf("\n[Noise is smooth, bounded and zero on the lattice]\n");
    float lo = 0.f, hi = 0.f;
    for (int i = 0; i < 4000; ++i) {
        const Vec3 p{i * 0.137f - 270.f, i * 0.071f, i * -0.093f};
        const float n = Noise::perlin(p);
        CHECK(std::abs(n - Noise::perlin(p + Vec3{1e-3f, 0, 0})) < 0.02f);
        lo = std::min(lo, n);
        hi = std::max(hi, n);
    }
    CHECK(lo < -0.4f && lo > -1.1f && hi > 0.4f && hi < 1.1f);
    CHECK(near(Noise::perlin({3, -7, 12}), 0.f));
}

static void test_marble_is_plausible_and_varied()
{
    std::printf("\n[Marble stays a valid colour and is veined]\n");
    float darkest = 1.f, lightest = 0.f;
    for (int i = 0; i < 4000; ++i) {
        const Vec3 c = Marble::colour({i * 0.0137f, i * 0.0071f, i * 0.0093f});
        CHECK(c.x > 0.f && c.x < 1.f && c.y > 0.f && c.y < 1.f && c.z > 0.f && c.z < 1.f);
        darkest  = std::min(darkest, c.x);
        lightest = std::max(lightest, c.x);
    }
    CHECK(lightest > 1.5f * darkest);
}

static void test_shaft_is_ribbed()
{
    std::printf("\n[Shafts have 28 raised ribs]\n");
    constexpr int N = 28 * 40;
    auto r = [](int i) { return PlateScene::shaftRadius(2.f * std::acos(-1.f) * i / N); };
    int peaks = 0;
    float lo = 1.f, hi = 0.f;
    for (int i = 0; i < N; ++i) {
        peaks += r(i) > r(i - 1) && r(i) > r(i + 1);
        lo = std::min(lo, r(i));
        hi = std::max(hi, r(i));
    }
    CHECK(peaks == 28);
    CHECK(near(hi, 0.47f, 1e-3f) && lo < 0.44f && lo > 0.40f);
}

static float slope(const Vec3& p) { return p.x; }  // rises towards +x at 45 degrees
static Vec3  stripes(const Vec3& p) { return p.x > 0.f ? Vec3{1, 0, 0} : Vec3{0, 1, 0}; }

static void test_solid_texture_and_relief()
{
    std::printf("\n[Textures replace the colour and relief tilts the normal]\n");
    World w;
    Material mat;
    mat.texture = stripes;
    mat.relief  = slope;
    const int m = w.addMaterial(mat);
    addQuad(w, {-5,0,-5}, {-5,0,5}, {5,0,5}, {5,0,-5}, m);
    w.key = {{-1000, 1000, 0}, {1, 1, 1}};         // faces the tilted normal squarely
    w.build();
    const Vec3 right = w.trace({{1, 1, 0}, {0, -1, 0}}), left = w.trace({{-1, 1, 0}, {0, -1, 0}});
    CHECK(near(right.x, 1.f, 5e-3f) && right.y == 0.f);
    CHECK(near(left.y, 1.f, 5e-3f) && left.x == 0.f);
}

static void test_teapot_retessellation()
{
    std::printf("\n[Teapot can be rebuilt at any resolution]\n");
    auto volume = [](const std::vector<std::array<Vec3, 3>>& mesh) {
        float v = 0.f;
        for (const auto& t : mesh) v += t[0].dot(t[1].cross(t[2])) / 6.f;
        return v;
    };
    // At the capture's own resolution, every captured triangle comes back,
    // including at the grid lines that were not used to rebuild the patches.
    Scene original;
    Teapot::addToScene(original, {0, 0, 0}, 0.5f, {});            // 0.5 undoes its scaling
    const auto same = Teapot::tessellate(7, 7);
    CHECK(std::abs(static_cast<int>(same.size()) -
                   static_cast<int>(original.patches.size())) <= 16);  // slivers at the poles
    float worst = 0.f;
    for (std::size_t i = 0; i < same.size(); i += 7) {
        float nearest = 1e9f;
        for (const auto& p : original.patches)
            nearest = std::min(nearest, (p.verts[0] - Vec3{0, 0.7875f, 0} - same[i][0]).length());
        worst = std::max(worst, nearest);
    }
    CHECK(worst < 5e-3f);

    const auto coarse = Teapot::tessellate(4, 2);
    CHECK(coarse.size() <= 32 * 4 * 2 * 2 && coarse.size() > 400);
    CHECK(volume(coarse) > 0.8f * volume(same) && volume(coarse) < volume(same));
}

int main()
{
    test_tree_matches_brute_force();
    test_shadow_and_diffuse();
    test_specular_highlight();
    test_mirror_reflects_tinted();
    test_image_orientation();
    test_scene_matches_plate();
    test_objects_sit_on_caps();
    test_teapot_retessellation();
    test_noise();
    test_marble_is_plausible_and_varied();
    test_shaft_is_ribbed();
    test_solid_texture_and_relief();
    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
