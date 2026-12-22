#include "noise.h"

#include <array>
#include <cmath>
#include <numeric>
#include <random>
#include <utility>

namespace Noise {

// A shuffled 0..255, repeated so that lookups need no wrapping.  The generator
// and shuffle are spelled out so every platform gives the same texture.
static std::array<int, 512> makePermutation()
{
    std::array<int, 512> p{};
    std::iota(p.begin(), p.begin() + 256, 0);
    std::minstd_rand rng(1988);
    for (int i = 255; i > 0; --i) std::swap(p[i], p[rng() % (i + 1)]);
    for (int i = 0; i < 256; ++i) p[256 + i] = p[i];
    return p;
}

static float fade(float t) { return t * t * t * (t * (t * 6.f - 15.f) + 10.f); }
static float mix(float a, float b, float t) { return a + (b - a) * t; }

// Dot product with one of 12 gradients that point to the edges of a cube.
static float gradient(int hash, float x, float y, float z)
{
    const int   h = hash & 15;
    const float u = h < 8 ? x : y;
    const float v = h < 4 ? y : (h == 12 || h == 14) ? x : z;
    return ((h & 1) ? -u : u) + ((h & 2) ? -v : v);
}

float perlin(Vec3 p)
{
    static const std::array<int, 512> P = makePermutation();
    const float fx = std::floor(p.x), fy = std::floor(p.y), fz = std::floor(p.z);
    const int   X = static_cast<int>(fx) & 255, Y = static_cast<int>(fy) & 255,
                Z = static_cast<int>(fz) & 255;
    const float x = p.x - fx, y = p.y - fy, z = p.z - fz;
    const float u = fade(x), v = fade(y), w = fade(z);

    auto corner = [&](int i, int j, int k) {
        return gradient(P[P[P[X + i] + Y + j] + Z + k], x - i, y - j, z - k);
    };
    auto layer = [&](int k) {
        return mix(mix(corner(0, 0, k), corner(1, 0, k), u),
                   mix(corner(0, 1, k), corner(1, 1, k), u), v);
    };
    return mix(layer(0), layer(1), w);
}

float fractal(Vec3 p, int octaves)
{
    float sum = 0.f, strength = 1.f;
    for (int i = 0; i < octaves; ++i) {
        sum += strength * perlin(p);
        p = p * 2.f + Vec3{17.3f, 5.1f, 9.7f};     // keep the lattices from lining up
        strength *= 0.5f;
    }
    return sum;
}

} // namespace Noise
