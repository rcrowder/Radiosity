#pragma once
#include "scene.h"

// ---------------------------------------------------------------------------
// Columns scene — a new scene inspired by the Arvo & Kirk (1987) landmark
// ray-traced image: six stone columns in a row, five surmounted by the five
// Platonic solids (tetrahedron, cube, octahedron, dodecahedron, icosahedron)
// and the sixth by the Utah Teapot.
//
// buildColumnsScene() fills scene.faces[] and scene.patches[] exactly as
// buildCornellBox() does — i.e. faces[] is populated, patches[] is left empty
// for the caller to fill by calling meshUniform() or DiscMesh::apply().
//
// The solids and teapot patches are appended AFTER meshing from main.cpp,
// using addColumnsObjects().
//
// Camera for this scene: stepback view from one end of the row so all six
// columns are visible.  Camera parameters are available via columnsCamera()
// (called from Render::reshape equivalent) — but rather than patching the
// renderer we specialise the GLUT reshape callback in main.cpp.
// ---------------------------------------------------------------------------
namespace Columns {

// Phase 1: register the room geometry (floor, ceiling, walls, light source).
// Columns (the stone pedestals) are also registered as faces here so the
// discontinuity mesher can split them.
void buildScene(Scene& scene);

// Phase 2: append solid / teapot patches AFTER meshing.
// face_id_base = scene.faces.size() at the time of the call (one id per object).
void addObjects(Scene& scene);

// Camera: eye, target, up for the column row view (scene-unit coords).
struct Camera { float ex,ey,ez, tx,ty,tz, ux,uy,uz, fov_deg; };
Camera getCamera();

} // namespace Columns
