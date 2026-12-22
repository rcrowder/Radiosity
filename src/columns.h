#pragma once
#include "scene.h"

// ---------------------------------------------------------------------------
// Columns scene — modelled on the Arvo & Kirk (1987) ray-traced image used on
// the cover of "An Introduction to Ray Tracing" (ed. Glassner, 1989): two rows
// of three stone columns on a blue floor, carrying the five Platonic solids
// and the Utah teapot.
//
// The original's mirror reflections and marble texture are not reproduced:
// radiosity models diffuse surfaces only.
//
// Usage: buildScene(), then meshUniform() or DiscMesh::apply(), then
// addObjects().  Meshing clears patches[], so objects must be added last.
// ---------------------------------------------------------------------------
namespace Columns {

constexpr float SLAB_W = 0.26f;   // width of the square slabs on each column
constexpr float TOP_Y  = 0.46f;   // height of the surface the objects rest on

// The lamp is small, so it needs a finer hemicube than the Cornell Box to give
// smooth direct light, and local smoothing to keep its shadows on the floor.
constexpr int   HEMICUBE_RES  = 128;
constexpr float SMOOTH_RADIUS = 0.04f;
constexpr float SMOOTH_POWER  = 3.f;

// Phase 1: register the floor, dark room, light and column slabs in faces[].
void buildScene(Scene& scene);

// Phase 2: append column shafts, solids and teapot to patches[].
// Every flat facet gets its own face_id, starting at scene.faces.size().
void addObjects(Scene& scene);

// Floor position of a column.  Slots 0-2 are the front row and 3-5 the back
// row, each from left to right as seen by the camera.
Vec3 columnBase(int slot);

// Camera: eye, target, up in scene units.
struct Camera { float ex,ey,ez, tx,ty,tz, ux,uy,uz, fov_deg; };
Camera getCamera();

} // namespace Columns
