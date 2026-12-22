// Convergence tests for the progressive refinement solver.
//
// Compile & run:  make test   (no GL dependency)

#include "radiosity.h"

#include <cmath>
#include <cstdio>
#include <vector>

static int g_pass = 0, g_fail = 0;

#define CHECK(cond) \
    do { \
        if (cond) { ++g_pass; } \
        else { ++g_fail; \
               std::printf("  FAIL  %s:%d  %s\n", __FILE__, __LINE__, #cond); } \
    } while (0)

// Two unit squares that see only each other: an emitter (E=1) and a reflector,
// both with reflectance 0.5.  Exact solution: B0 = 4/3, B1 = 2/3.
static Scene makeTwoPatchScene()
{
    Scene scene;
    const Vec3 half{0.5f, 0.5f, 0.5f};
    scene.addPatch({0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}, {1,1,1}, half, 0);
    scene.addPatch({0,0,1}, {0,1,1}, {1,1,1}, {1,0,1}, {},      half, 1);
    return scene;
}

static const std::vector<float> FORM_FACTORS{0.f, 1.f, 1.f, 0.f};

static void test_converges_to_exact_solution()
{
    std::printf("\n[Solver converges to the exact solution]\n");
    Scene scene = makeTwoPatchScene();
    CHECK(Radiosity::solve(scene, FORM_FACTORS));
    CHECK(std::abs(scene.patches[0].radiosity.x - 4.f / 3.f) < 1e-3f);
    CHECK(std::abs(scene.patches[1].radiosity.x - 2.f / 3.f) < 1e-3f);
}

static void test_reports_step_limit()
{
    std::printf("\n[Solver reports hitting the step limit]\n");
    Scene scene = makeTwoPatchScene();
    CHECK(!Radiosity::solve(scene, FORM_FACTORS, 1));
    // Exactly one shot was made: emitter -> reflector.
    CHECK(std::abs(scene.patches[0].radiosity.x - 1.0f) < 1e-6f);
    CHECK(std::abs(scene.patches[1].radiosity.x - 0.5f) < 1e-6f);
}

int main()
{
    test_converges_to_exact_solution();
    test_reports_step_limit();
    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
