#pragma once
#include "scene.h"

// Marble as a solid texture: a function of position in space, so its veins run
// through the edges of a block as if it had been carved.
namespace Marble {

Vec3  colour(const Vec3& p);                       // diffuse reflectance (linear)
float height(const Vec3& p);                       // surface relief: cracks are below zero

} // namespace Marble
