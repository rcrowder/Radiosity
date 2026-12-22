#pragma once
#include "scene.h"

// ---------------------------------------------------------------------------
// Platonic solids — add as radiosity patches to a Scene.
//
// All five convex regular polyhedra (Arvo & Kirk 1987):
//   addTetrahedron  — 4 triangular faces
//   addCube         — 6 square faces  (12 triangle patches)
//   addOctahedron   — 8 triangular faces
//   addDodecahedron — 12 pentagonal faces  (36 triangles)
//   addIcosahedron  — 20 triangular faces
//
// Convention (matches Teapot::addToScene):
//   origin  — centroid of the base (bottom centre of bounding box).
//   scale   — edge length / canonical edge length (see per-solid notes).
//   reflectance — diffuse surface colour.
//   face_id_base — face_id assigned to all patches of this solid.
//
// All solids are oriented with +Y up and centred horizontally over origin.
// The solid rests with its lowest vertex/face at origin.y.
// ---------------------------------------------------------------------------
namespace Platonic {

void addTetrahedron (Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id);
void addCube        (Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id);
void addOctahedron  (Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id);
void addDodecahedron(Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id);
void addIcosahedron (Scene& scene, Vec3 origin, float scale,
                     Vec3 reflectance, int face_id);

} // namespace Platonic
