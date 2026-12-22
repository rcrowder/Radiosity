#pragma once
#include "raytrace.h"

#include <array>
#include <vector>

// ---------------------------------------------------------------------------
// "The six platonic solids" — a recreation of the ray-traced image by James
// Arvo and David Kirk (1988), printed as a colour plate in, and on the cover
// of, "An Introduction to Ray Tracing" (ed. Glassner, 1989).
//
// The camera, lamp, columns and object poses were fitted by least squares to
// points measured on the printed plate.  One unit is the width of a slab.
//
// Slots 0-2 are the front row and 3-5 the taller back row, left to right:
// cube, tetrahedron, octahedron / dodecahedron, teapot, icosahedron.
// ---------------------------------------------------------------------------
namespace PlateScene {

RayTrace::World  buildWorld();
RayTrace::Camera camera();                         // for a square image

Vec3 baseTop(int slot);                            // centre of a base slab's top
Vec3 capTop(int slot);                             // centre of the surface objects sit on
float shaftRadius(float angle);                    // ribbed outline, angle in radians
std::vector<std::array<Vec3, 3>> objectTriangles(int slot);

} // namespace PlateScene
