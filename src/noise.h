#pragma once
#include "scene.h"

// Solid (three-dimensional) noise for procedural textures.
//   K. Perlin, "An image synthesizer", SIGGRAPH '85;
//   K. Perlin, "Improving noise", SIGGRAPH '02.
namespace Noise {

// Smooth gradient noise, roughly in [-1, 1]; zero at whole-number coordinates.
float perlin(Vec3 p);

// Sum of `octaves` layers of noise, each half the size and strength of the last.
float fractal(Vec3 p, int octaves);

} // namespace Noise
