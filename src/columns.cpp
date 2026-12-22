#include "columns.h"
#include "platonic.h"
#include "teapot.h"
#include <cmath>

/*
 * Columns scene — inspired by Arvo & Kirk (1987).
 *
 * Room dimensions (scene units, 1 unit = 555 mm):
 *   Width  (X):  0 … 2.0   (= 1110 mm ≈ 3.6 ft)
 *   Height (Y):  0 … 1.8   (= 999 mm  ≈ 3.3 ft)
 *   Depth  (Z):  0 … 2.5   (= 1387 mm ≈ 4.6 ft)
 *
 * Six columns arranged along the central Z axis, equally spaced,
 * centred at X = W/2 = 1.0.  Column base starts at Y = 0.
 *   Column cross-section: 0.18 × 0.18 (scene units).
 *   Column height: 0.80.
 *   Pedestal cap (thicker disk on top): 0.22 × 0.22 × 0.04, centred on column.
 *
 * Objects sit on top of the pedestal cap (y = col_h + cap_h):
 *   Col 0: Tetrahedron  (scale = edge length 0.14 scene units)
 *   Col 1: Cube         (scale = edge length 0.12)
 *   Col 2: Octahedron   (scale = edge length 0.14)
 *   Col 3: Dodecahedron (scale = edge length 0.09)
 *   Col 4: Icosahedron  (scale = edge length 0.10)
 *   Col 5: Teapot       (scale parameter 0.040)
 *
 * Camera: inside the room in a front corner, looking diagonally down the row
 * so that all 6 columns are visible.
 */

namespace Columns {

// ---- Scene constants -------------------------------------------------------
static constexpr float W  = 2.0f;   // room width  (X)
static constexpr float H  = 1.8f;   // room height (Y)
static constexpr float D  = 3.6f;   // room depth  (Z) — long axis of column row

static constexpr float COL_W  = 0.16f;  // column width/depth (square cross-section)
static constexpr float COL_H  = 0.72f;  // column height
static constexpr float CAP_W  = 0.22f;  // pedestal cap width
static constexpr float CAP_H  = 0.04f;  // pedestal cap height
static constexpr float OBJ_Y  = COL_H + CAP_H;  // y of object base

static constexpr int   N_COL  = 6;
static constexpr float COL_X  = W * 0.5f;          // all columns centred on X
static constexpr float COL_Z0 = 0.50f;             // z of first column centre
static constexpr float COL_DZ = (D - 1.0f) / 5.f; // z spacing between columns

// Colours
static constexpr Vec3 black {};
static constexpr Vec3 white  {0.78f, 0.78f, 0.78f};
static constexpr Vec3 stone  {0.60f, 0.55f, 0.48f};   // warm grey for columns
static constexpr Vec3 red    {0.63f, 0.06f, 0.05f};
static constexpr Vec3 green  {0.14f, 0.45f, 0.09f};
static constexpr Vec3 light_e{10.0f, 10.0f, 10.0f};

// Column centre positions
static float col_z(int i) { return COL_Z0 + i * COL_DZ; }

// ---- addBox: register a rectangular box (6 faces) as logical Faces ---------
static void addBox(Scene& scene,
                   float x0, float y0, float z0,
                   float x1, float y1, float z1,
                   Vec3 refl, const char* name_prefix, bool is_box)
{
    char n[64];
    // Bottom (-Y)
    std::snprintf(n, sizeof(n), "%s-bot", name_prefix);
    scene.addFace({x0,y0,z0},{x1,y0,z0},{x1,y0,z1},{x0,y0,z1}, black, refl, n, is_box);
    // Top (+Y)
    std::snprintf(n, sizeof(n), "%s-top", name_prefix);
    scene.addFace({x0,y1,z0},{x0,y1,z1},{x1,y1,z1},{x1,y1,z0}, black, refl, n, is_box);
    // Front (-Z)
    std::snprintf(n, sizeof(n), "%s-frt", name_prefix);
    scene.addFace({x0,y0,z0},{x0,y1,z0},{x1,y1,z0},{x1,y0,z0}, black, refl, n, is_box);
    // Back (+Z)
    std::snprintf(n, sizeof(n), "%s-bak", name_prefix);
    scene.addFace({x1,y0,z1},{x1,y1,z1},{x0,y1,z1},{x0,y0,z1}, black, refl, n, is_box);
    // Left (-X)
    std::snprintf(n, sizeof(n), "%s-lft", name_prefix);
    scene.addFace({x0,y0,z1},{x0,y1,z1},{x0,y1,z0},{x0,y0,z0}, black, refl, n, is_box);
    // Right (+X)
    std::snprintf(n, sizeof(n), "%s-rgt", name_prefix);
    scene.addFace({x1,y0,z0},{x1,y1,z0},{x1,y1,z1},{x1,y0,z1}, black, refl, n, is_box);
}

// ---- Phase 1 ---------------------------------------------------------------

void buildScene(Scene& scene)
{
    scene.faces.clear();
    scene.patches.clear();
    scene.box_start = 0;

    // ── Room surfaces ──────────────────────────────────────────────────────
    // Winding matters: normals must point into the room.
    // Floor
    scene.addFace({0,0,0},{0,0,D},{W,0,D},{W,0,0}, black, white, "Floor");

    // Ceiling (two strips flanking the light; light is centred along Z at y=H)
    // Light opening: x in [0.7,1.3], z in [0.5*D-0.3, 0.5*D+0.3]
    constexpr float LX0 = 0.70f, LX1 = 1.30f;
    constexpr float LZ0 = D*0.5f - 0.30f, LZ1 = D*0.5f + 0.30f;

    // Front ceiling strip (z=0..LZ0)
    scene.addFace({0,H,0},{W,H,0},{W,H,LZ0},{0,H,LZ0}, black, white, "Ceiling-frt");
    // Back ceiling strip (z=LZ1..D)
    scene.addFace({0,H,LZ1},{W,H,LZ1},{W,H,D},{0,H,D}, black, white, "Ceiling-bak");
    // Left ceiling strip (x=0..LX0, z=LZ0..LZ1)
    scene.addFace({0,H,LZ0},{LX0,H,LZ0},{LX0,H,LZ1},{0,H,LZ1}, black, white, "Ceiling-lft");
    // Right ceiling strip (x=LX1..W, z=LZ0..LZ1)
    scene.addFace({LX1,H,LZ0},{W,H,LZ0},{W,H,LZ1},{LX1,H,LZ1}, black, white, "Ceiling-rgt");

    // Back wall (+Z)
    scene.addFace({0,0,D},{0,H,D},{W,H,D},{W,0,D}, black, white, "Back wall");
    // Front wall (-Z, behind the camera)
    scene.addFace({W,0,0},{W,H,0},{0,H,0},{0,0,0}, black, white, "Front wall");
    // Left wall (-X)
    scene.addFace({0,0,0},{0,H,0},{0,H,D},{0,0,D}, black, green, "Left(green)");
    // Right wall (+X)
    scene.addFace({W,0,D},{W,H,D},{W,H,0},{W,0,0}, black, red,   "Right(red)");

    // Light (flush with ceiling, coplanar)
    scene.addFace({LX0,H,LZ0},{LX1,H,LZ0},{LX1,H,LZ1},{LX0,H,LZ1}, light_e, black, "Light");

    // ── Columns and pedestal caps ──────────────────────────────────────────
    char name[64];
    for (int i = 0; i < N_COL; ++i) {
        const float cz = col_z(i);
        // Column shaft
        std::snprintf(name, sizeof(name), "Col%d", i);
        addBox(scene,
               COL_X - COL_W*0.5f, 0.f,      cz - COL_W*0.5f,
               COL_X + COL_W*0.5f, COL_H,    cz + COL_W*0.5f,
               stone, name, /*is_box=*/true);
        // Pedestal cap
        std::snprintf(name, sizeof(name), "Cap%d", i);
        addBox(scene,
               COL_X - CAP_W*0.5f, COL_H,    cz - CAP_W*0.5f,
               COL_X + CAP_W*0.5f, COL_H+CAP_H, cz + CAP_W*0.5f,
               stone, name, /*is_box=*/true);
    }
}

// ---- Phase 2: solid / teapot patches AFTER meshing -------------------------

void addObjects(Scene& scene)
{
    // Arvo & Kirk ordering: tetrahedron, cube, octahedron, dodecahedron,
    // icosahedron, teapot.
    //
    // Each object sits on the pedestal cap top face at y = OBJ_Y,
    // centred horizontally at (COL_X, col_z(i)).
    //
    // face_id are assigned sequentially from scene.faces.size() onward,
    // which is stable because we do NOT push any new faces here.

    const Vec3 gold    {0.85f, 0.65f, 0.20f};
    const Vec3 silver  {0.80f, 0.80f, 0.82f};
    const Vec3 bronze  {0.72f, 0.45f, 0.20f};
    const Vec3 copper  {0.72f, 0.45f, 0.20f};
    const Vec3 ivory   {0.90f, 0.88f, 0.78f};
    const Vec3 teapot_col {0.78f, 0.78f, 0.78f};

    // face_ids assigned sequentially
    int fid = static_cast<int>(scene.faces.size());

    for (int i = 0; i < N_COL; ++i) {
        const float cz    = col_z(i);
        const Vec3  base  = { COL_X, OBJ_Y, cz };

        switch (i) {
            case 0:  // Tetrahedron
                Platonic::addTetrahedron (scene, base, 0.14f, gold,   fid++); break;
            case 1:  // Cube
                Platonic::addCube        (scene, base, 0.12f, silver, fid++); break;
            case 2:  // Octahedron
                Platonic::addOctahedron  (scene, base, 0.14f, bronze, fid++); break;
            case 3:  // Dodecahedron
                Platonic::addDodecahedron(scene, base, 0.09f, ivory,  fid++); break;
            case 4:  // Icosahedron
                Platonic::addIcosahedron (scene, base, 0.10f, copper, fid++); break;
            case 5:  // Teapot
                // Teapot::addToScene with divs=6, is_box=true
                Teapot::addToScene(scene, base, 0.038f, teapot_col, 6, true, fid++);
                break;
        }
    }
}

// ---- Camera ----------------------------------------------------------------

Camera getCamera()
{
    // Stand in a front corner of the closed room, off to one side of the row,
    // so that the nearest column does not hide the ones behind it.
    Camera c;
    c.ex = 0.10f;      c.ey = OBJ_Y + 0.40f;   c.ez = 0.08f;
    c.tx = COL_X;      c.ty = OBJ_Y - 0.10f;   c.tz = 1.30f;
    c.ux = 0.f;        c.uy = 1.f;              c.uz = 0.f;
    c.fov_deg = 60.f;
    return c;
}

} // namespace Columns
