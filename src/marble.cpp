#include "marble.h"
#include "noise.h"

#include <algorithm>
#include <cmath>

namespace Marble {

// Colours are linear, chosen by eye against the printed plate.
static constexpr Vec3 STONE {0.46f, 0.385f, 0.27f};
static constexpr Vec3 VEIN  {0.17f, 0.125f, 0.055f};
static constexpr Vec3 CRACK {0.045f, 0.035f, 0.02f};

static Vec3 mix(const Vec3& a, const Vec3& b, float t) { return a + (b - a) * t; }

static float smoothstep(float lo, float hi, float x)
{
    const float t = std::clamp((x - lo) / (hi - lo), 0.f, 1.f);
    return t * t * (3.f - 2.f * t);
}

// Bend space with slow noise so that straight features swirl.
static Vec3 swirl(const Vec3& p, float frequency, float amount)
{
    const Vec3 q = p * frequency;
    return p + Vec3{Noise::fractal(q + Vec3{3.1f, 0.f, 7.7f}, 2),
                    Noise::fractal(q + Vec3{11.9f, 5.3f, 1.3f}, 2),
                    Noise::fractal(q + Vec3{0.7f, 13.1f, 4.9f}, 2)} * amount;
}

// 1 on the zero level of a noise field, falling to 0 at `width`: a thin sheet
// that shows up as a curved line where a surface cuts it.
static float sheet(float noise, float width)
{
    return 1.f - smoothstep(0.f, width, std::abs(noise));
}

static float veins(const Vec3& p)
{
    // Strong, slow swirling stretches the sheets into long flowing strands.
    const Vec3  q     = swirl(p, 1.3f, 0.75f);
    const float where = smoothstep(-0.10f, 0.35f, Noise::perlin(p * 3.1f + Vec3{5.5f, 1.5f, 8.5f}));
    const float width = 0.10f + 0.16f * where;     // strands swell where they are strongest
    const float major = sheet(Noise::perlin(q * 3.4f), width) * where;
    const float minor = sheet(Noise::perlin(q * 6.1f + Vec3{4.7f, 2.9f, 6.3f}), 0.12f);
    const float faint = smoothstep(0.05f, 0.40f, Noise::perlin(p * 4.3f + Vec3{7.1f, 0.6f, 2.8f}));
    return std::max(major, 0.75f * minor * faint);
}

static float cracks(const Vec3& p)
{
    const Vec3  q     = swirl(p, 6.f, 0.08f);
    const float where = smoothstep(0.30f, 0.46f, Noise::perlin(p * 9.f + Vec3{2.2f, 6.6f, 4.4f}));
    return sheet(Noise::perlin(q * 8.f + Vec3{1.1f, 8.8f, 3.3f}), 0.07f) * where;
}

Vec3 colour(const Vec3& p)
{
    const float grain = 1.f + 0.10f * Noise::fractal(p * 14.f, 2);
    const Vec3  stone = mix(STONE, VEIN, 0.85f * veins(p)) * grain;
    return mix(stone, CRACK, 0.75f * cracks(p));
}

float height(const Vec3& p)
{
    return -0.010f * cracks(p) - 0.0035f * veins(p) + 0.0012f * Noise::perlin(p * 22.f);
}

} // namespace Marble
