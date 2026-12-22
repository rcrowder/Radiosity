#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <thread>
#include <GL/glut.h>
#include "scene.h"
#include "hemicube.h"
#include "radiosity.h"
#include "render.h"
#include "discmesh.h"
#include "teapot.h"
#include "columns.h"
#include "memory_check.h"
#include "plate_scene.h"
#include "ppm.h"
#include "raytrace.h"

static Scene g_scene;
static bool  g_save_next_frame = true;   // auto-save on the first rendered frame

static void saveScreenshot()
{
    Render::saveScreenshot(g_scene, "output.ppm",
                           glutGet(GLUT_WINDOW_WIDTH),
                           glutGet(GLUT_WINDOW_HEIGHT));
}

// Print an error and return false if the form factors would not fit in memory.
static bool solveFitsInMemory()
{
    const auto needed    = MemoryCheck::formFactorBytes(g_scene.patches.size());
    const auto available = MemoryCheck::availableBytes();
    if (MemoryCheck::fits(needed, available)) return true;

    constexpr double GB = 1e9;
    std::fprintf(stderr,
                 "ERROR: solving %zu patches needs %.1f GB for form factors, but only "
                 "%.1f GB of memory is available.\n"
                 "Use --no-radiosity (-n) to view the mesh without solving.\n",
                 g_scene.patches.size(), needed / GB, *available / GB);
    return false;
}

static void display()
{
    Render::draw(g_scene);
    if (g_save_next_frame) {
        saveScreenshot();
        g_save_next_frame = false;
    }
    glutSwapBuffers();
}

static void reshape(int w, int h)
{
    Render::reshape(w, h);
}

static void keyboard(unsigned char key, int /*x*/, int /*y*/)
{
    if (key == 27 || key == 'q') std::exit(0);   // ESC or q to quit
    if (key == 's') {                            // 's' to save a screenshot
        saveScreenshot();
    }
    if (key == 'w') {                            // 'w' to toggle wireframe
        static bool wf = false;
        wf = !wf;
        Render::setWireframe(wf);
        glutPostRedisplay();
    }
}

// Ray trace the Arvo & Kirk plate to output.ppm.  Needs no window.
static int rayTracePlate()
{
    constexpr int SIZE = 1000, SAMPLES = 4;
    const int threads = std::max(1u, std::thread::hardware_concurrency());
    std::printf("Ray tracing \"The six platonic solids\" (Arvo & Kirk 1988), %dx%d...\n", SIZE, SIZE);
    const auto image = RayTrace::render(PlateScene::buildWorld(), PlateScene::camera(),
                                        SIZE, SIZE, SAMPLES, threads);
    if (!Ppm::write("output.ppm", SIZE, SIZE, image.data())) return EXIT_FAILURE;
    std::printf("Image saved to 'output.ppm'\n");
    return EXIT_SUCCESS;
}

int main(int argc, char** argv)
{
    // Parse flags before passing argc/argv to GLUT
    bool use_disc_mesh  = false;
    bool skip_radiosity = false;
    bool add_teapot     = false;
    bool use_columns    = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--disc-mesh") == 0 ||
            std::strcmp(argv[i], "-d") == 0)
            use_disc_mesh = true;
        if (std::strcmp(argv[i], "--no-radiosity") == 0 ||
            std::strcmp(argv[i], "-n") == 0)
            skip_radiosity = true;
        if (std::strcmp(argv[i], "--teapot") == 0 ||
            std::strcmp(argv[i], "-t") == 0)
            add_teapot = true;
        if (std::strcmp(argv[i], "--columns") == 0 ||
            std::strcmp(argv[i], "-C") == 0)
            use_columns = true;
        if (std::strcmp(argv[i], "--raytrace") == 0 ||
            std::strcmp(argv[i], "-r") == 0)
            return rayTracePlate();
    }

    // Build scene
    if (use_columns) {
        std::printf("Building Columns scene (Arvo & Kirk 1987)...\n");
        Columns::buildScene(g_scene);
    } else {
        std::printf("Building Cornell Box scene...\n");
        g_scene.buildCornellBox();
    }

    std::printf("  %zu logical faces\n", g_scene.faces.size());

    if (use_disc_mesh) {
        std::printf("Meshing: discontinuity meshing (D0 critical lines, Lischinski 1992)\n");
        DiscMesh::apply(g_scene);
    } else {
        std::printf("Meshing: uniform grid (W=10, B=4)\n");
        g_scene.meshUniform(10, 4);
    }
    std::printf("  %zu room patches\n", g_scene.patches.size());

    // Object patches are added AFTER meshing: both meshUniform and DiscMesh call
    // patches.clear() internally, which would wipe any pre-added patches.
    if (use_columns) {
        std::printf("Adding Platonic solids + teapot to columns scene...\n");
        Columns::addObjects(g_scene);
        std::printf("  %zu total patches (room + columns + objects)\n", g_scene.patches.size());
    } else if (add_teapot) {
        // Short block top-face centroid (Cornell coords, S = 1/555)
        constexpr float S  = 1.f / 555.f;
        constexpr float tx = (130.f + 82.f + 240.f + 290.f) * 0.25f * S;
        constexpr float ty =  165.f * S;
        constexpr float tz = ( 65.f + 225.f + 272.f + 114.f) * 0.25f * S;
        // Scale: GLUT height 1.575 × NORM(2) × scale ≈ 0.17 scene units (~94 mm).
        constexpr float TS = 0.054f;
        Vec3 white{0.78f, 0.78f, 0.78f};
        std::printf("Adding Utah Teapot (scale=%.3f)...\n", TS);
        Teapot::addToScene(g_scene, {tx, ty, tz}, TS, white, 6);
        std::printf("  %zu total patches (room + teapot)\n", g_scene.patches.size());
    } else {
        std::printf("  %zu patches\n", g_scene.patches.size());
    }

    if (!skip_radiosity && !solveFitsInMemory()) return EXIT_FAILURE;

    // Initialise OpenGL now — computeFormFactors uses FBO and needs a GL context.
    glutInit(&argc, argv);
    glutInitDisplayMode(GLUT_DOUBLE | GLUT_RGB | GLUT_DEPTH);
    glutInitWindowSize(640, 480);
    const char* title =
        use_columns    ? "Radiosity — Columns (Arvo & Kirk 1987)" :
        use_disc_mesh  ? (add_teapot ? "Radiosity — disc-mesh + teapot"
                                    : "Radiosity — disc-mesh (Lischinski 1992)") :
                         (add_teapot ? "Radiosity — uniform mesh + teapot"
                                    : "Radiosity — uniform mesh (Cohen 1988)");
    glutCreateWindow(title);
    if (use_columns) {
        auto cam = Columns::getCamera();
        Render::setCamera(cam.ex, cam.ey, cam.ez,
                          cam.tx, cam.ty, cam.tz,
                          cam.ux, cam.uy, cam.uz,
                          cam.fov_deg);
        Render::setSmoothing(Columns::SMOOTH_RADIUS, Columns::SMOOTH_POWER);
    }
    Render::init();

    if (skip_radiosity) {
        // No solve: use reflectance as flat colour so non-emissive surfaces are
        // visible (otherwise radiosity = emission = 0 → all black).
        for (auto& p : g_scene.patches)
            if (p.radiosity.x == 0.f && p.radiosity.y == 0.f && p.radiosity.z == 0.f)
                p.radiosity = p.reflectance;
        std::printf("Radiosity skipped (--no-radiosity); rendering geometry only.\n");
    } else {
        // Compute form factors via GPU FBO hemicube (requires active GL context).
        const int hemi_res = use_columns ? Columns::HEMICUBE_RES : 64;
        std::printf("Computing form factors (hemicube res=%d, GPU FBO)...\n", hemi_res);
        auto F = Hemicube::computeFormFactors(g_scene, hemi_res,
                                             /*light_from_receivers=*/use_columns);

        // Solve radiosity with progressive refinement
        std::printf("Solving radiosity (progressive refinement)...\n");
        Radiosity::solve(g_scene, F);

        // Print per-face averaged radiosity, grouped by face_id.
        std::printf("Per-face average radiosity:\n");
        const int nf = static_cast<int>(g_scene.faces.size());
        std::vector<Vec3> face_sum(nf, Vec3{});
        std::vector<int>  face_cnt(nf, 0);
        for (const auto& p : g_scene.patches) {
            if (p.face_id >= 0 && p.face_id < nf) {
                face_sum[p.face_id] = face_sum[p.face_id] + p.radiosity;
                face_cnt[p.face_id]++;
            }
        }
        for (int fi = 0; fi < nf; ++fi) {
            if (face_cnt[fi] == 0) continue;
            Vec3 avg = face_sum[fi] * (1.f / face_cnt[fi]);
            std::printf("  %-14s  B=(%.3f, %.3f, %.3f)  (%d patches)\n",
                        g_scene.faces[fi].name.c_str(), avg.x, avg.y, avg.z, face_cnt[fi]);
        }
    }

    glutDisplayFunc(display);
    glutReshapeFunc(reshape);
    glutKeyboardFunc(keyboard);

    std::printf("\nPress ESC or 'q' to quit.  's' = screenshot  'w' = wireframe\n");
    std::printf("Scene:           %s\n",
                use_columns ? "columns (--columns / -C)" : "Cornell Box (default)");
    std::printf("Meshing mode:    %s\n",
                use_disc_mesh ? "discontinuity (--disc-mesh / -d)" : "uniform (default)");
    std::printf("Radiosity solve: %s\n",
                skip_radiosity ? "skipped (--no-radiosity / -n)" : "enabled");
    glutMainLoop();
    return 0;
}
