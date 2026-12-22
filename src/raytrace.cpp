#include "raytrace.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>
#include <thread>

namespace RayTrace {

static constexpr float EPS       = 1e-4f;          // keeps rays off their own surface
static constexpr int   LEAF_SIZE = 4;

static float component(const Vec3& v, int axis)
{
    return axis == 0 ? v.x : axis == 1 ? v.y : v.z;
}
static Vec3 lower(const Vec3& a, const Vec3& b)
{
    return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)};
}
static Vec3 upper(const Vec3& a, const Vec3& b)
{
    return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)};
}

int World::addMaterial(const Material& m)
{
    materials_.push_back(m);
    return static_cast<int>(materials_.size()) - 1;
}

void World::addTriangle(Vec3 a, Vec3 b, Vec3 c, int material)
{
    const Vec3 e1 = b - a, e2 = c - a;
    triangles_.push_back({a, e1, e2, e1.cross(e2).normalized(), material});
    nodes_.clear();                                // any existing tree is stale
}

// ---- Bounding-box tree -----------------------------------------------------

void World::build()
{
    nodes_.clear();
    order_.resize(triangles_.size());
    std::iota(order_.begin(), order_.end(), 0);
    if (triangles_.empty()) return;
    nodes_.push_back({{}, {}, 0, static_cast<int>(triangles_.size())});
    split(0);
}

void World::split(int node)
{
    constexpr float INF = std::numeric_limits<float>::infinity();
    const int first = nodes_[node].first, count = nodes_[node].count;
    auto centre = [&](int i) {
        const Triangle& t = triangles_[i];
        return t.a + (t.e1 + t.e2) * (1.f / 3.f);
    };

    Vec3 lo{INF, INF, INF}, hi{-INF, -INF, -INF}, clo = lo, chi = hi;
    for (int k = first; k < first + count; ++k) {
        const Triangle& t = triangles_[order_[k]];
        for (const Vec3& v : {t.a, t.a + t.e1, t.a + t.e2}) {
            lo = lower(lo, v);
            hi = upper(hi, v);
        }
        clo = lower(clo, centre(order_[k]));
        chi = upper(chi, centre(order_[k]));
    }
    nodes_[node].lo = lo;
    nodes_[node].hi = hi;
    if (count <= LEAF_SIZE) return;

    // Split at the median along the axis where the centres spread the most.
    const Vec3 size = chi - clo;
    const int  axis = size.x > size.y ? (size.x > size.z ? 0 : 2) : (size.y > size.z ? 1 : 2);
    const int  half = count / 2;
    const auto begin = order_.begin() + first;
    std::nth_element(begin, begin + half, begin + count, [&](int i, int j) {
        return component(centre(i), axis) < component(centre(j), axis);
    });

    const int child = static_cast<int>(nodes_.size());
    nodes_.push_back({{}, {}, first, half});
    nodes_.push_back({{}, {}, first + half, count - half});
    nodes_[node].first = child;
    nodes_[node].count = 0;
    split(child);
    split(child + 1);
}

// Call v(triangle index) for triangles whose box the ray enters before `limit`,
// which v may shorten.  v returns true to stop early.
template <class Visit>
void World::visit(const Ray& ray, const float& limit, Visit&& v) const
{
    if (nodes_.empty()) {
        for (int i = 0; i < static_cast<int>(triangles_.size()); ++i)
            if (v(i)) return;
        return;
    }
    const Vec3 inv{1.f / ray.dir.x, 1.f / ray.dir.y, 1.f / ray.dir.z};
    auto enters = [&](const Node& n) {
        float t0 = 0.f, t1 = limit;
        for (int k = 0; k < 3; ++k) {
            const float o = component(ray.origin, k), d = component(inv, k);
            float a = (component(n.lo, k) - o) * d, b = (component(n.hi, k) - o) * d;
            if (a > b) std::swap(a, b);
            // Comparisons are ordered so that NaN (0 * inf) leaves the range alone.
            t0 = a > t0 ? a : t0;
            t1 = b < t1 ? b : t1;
        }
        return t0 <= t1 * (1.f + 1e-6f);
    };
    int stack[64], top = 0;                        // median splits keep depth ~log2(n)
    stack[top++] = 0;
    while (top > 0) {
        const Node& n = nodes_[stack[--top]];
        if (!enters(n)) continue;
        if (n.count == 0) {
            stack[top++] = n.first;
            stack[top++] = n.first + 1;
            continue;
        }
        for (int k = n.first; k < n.first + n.count; ++k)
            if (v(order_[k])) return;
    }
}

// Möller-Trumbore, both sides.  Returns the distance, or 0 for a miss.
static float hitDistance(const Ray& ray, const Vec3& a, const Vec3& e1, const Vec3& e2)
{
    const Vec3  p   = ray.dir.cross(e2);
    const float det = e1.dot(p);
    if (std::abs(det) < 1e-12f) return 0.f;
    const float inv = 1.f / det;
    const Vec3  s   = ray.origin - a;
    const float u   = s.dot(p) * inv;
    if (u < 0.f || u > 1.f) return 0.f;
    const Vec3  q   = s.cross(e1);
    const float w   = ray.dir.dot(q) * inv;
    if (w < 0.f || u + w > 1.f) return 0.f;
    const float t = e2.dot(q) * inv;
    return t > EPS ? t : 0.f;
}

Hit World::intersect(const Ray& ray) const
{
    Hit   best;
    float limit = std::numeric_limits<float>::infinity();
    visit(ray, limit, [&](int i) {
        const float t = hitDistance(ray, triangles_[i].a, triangles_[i].e1, triangles_[i].e2);
        if (t > 0.f && t < limit) {
            limit = t;
            best  = {t, i};
        }
        return false;
    });
    return best;
}

bool World::occluded(const Ray& ray, float distance) const
{
    bool blocked = false;
    visit(ray, distance, [&](int i) {
        const float t = hitDistance(ray, triangles_[i].a, triangles_[i].e1, triangles_[i].e2);
        blocked = t > 0.f && t < distance;
        return blocked;
    });
    return blocked;
}

// ---- Shading ---------------------------------------------------------------

// Tilt n by the slope of a relief function along the surface (Blinn 1978).
static Vec3 bumped(const Vec3& n, const Vec3& p, float (*relief)(const Vec3&))
{
    constexpr float STEP = 2e-3f;
    const float h = relief(p);
    const Vec3 slope = Vec3{relief(p + Vec3{STEP, 0.f, 0.f}) - h,
                            relief(p + Vec3{0.f, STEP, 0.f}) - h,
                            relief(p + Vec3{0.f, 0.f, STEP}) - h} * (1.f / STEP);
    return (n - (slope - n * n.dot(slope))).normalized();
}

Vec3 World::trace(const Ray& ray, int bounces) const
{
    const Hit hit = intersect(ray);
    return hit.triangle < 0 ? background : shade(ray, hit, bounces);
}

Vec3 World::shade(const Ray& ray, const Hit& hit, int bounces) const
{
    const Triangle& tri = triangles_[hit.triangle];
    const Material& m   = materials_[tri.material];
    const Vec3 n = tri.normal.dot(ray.dir) < 0.f ? tri.normal : -tri.normal;
    const Vec3 p = ray.origin + ray.dir * hit.t + n * EPS;
    const Vec3 s = m.relief ? bumped(n, p, m.relief) : n;      // shading normal
    const Vec3 diffuse = m.texture ? m.texture(p) : m.diffuse;

    Vec3 light = ambient, highlight;
    const Vec3  to_key   = key.position - p;
    const float distance = to_key.length();
    const Vec3  l        = to_key.normalized();
    const float facing   = s.dot(l);
    if (facing > 0.f && n.dot(l) > 0.f && !occluded({p, l}, distance)) {
        light += key.colour * facing;
        const float gloss = std::max(0.f, s.dot((l - ray.dir).normalized()));
        highlight = m.specular * key.colour * std::pow(gloss, m.shininess);
    }
    if (m.fill_lit)
        for (const auto& f : fills)
            light += f.colour * std::max(0.f, s.dot(f.direction));

    Vec3 colour = diffuse * light + highlight + m.glow;
    if (bounces > 0 && m.reflect.dot(m.reflect) > 0.f) {
        const Vec3 r = (ray.dir - s * (2.f * s.dot(ray.dir))).normalized();
        colour += m.reflect * trace({p, r}, bounces - 1);
    }
    return colour;
}

// ---- Image -----------------------------------------------------------------

static unsigned char toByte(float linear)
{
    const float v = std::pow(std::clamp(linear, 0.f, 1.f), 1.f / 2.2f);
    return static_cast<unsigned char>(std::lround(v * 255.f));
}

std::vector<unsigned char> render(const World& world, const Camera& camera,
                                  int w, int h, int samples, int threads)
{
    std::vector<unsigned char> image(static_cast<std::size_t>(w) * h * 3);
    const Vec3 right = camera.forward.cross(camera.up).normalized();

    auto pixel = [&](int x, int y) {
        Vec3 sum;
        for (int s = 0; s < samples * samples; ++s) {
            const float sx = x + (s % samples + 0.5f) / samples;
            const float sy = y + (s / samples + 0.5f) / samples;
            const Vec3 dir = camera.forward
                           + right     * ((2.f * sx / w - 1.f) * camera.tan_half_x)
                           + camera.up * ((1.f - 2.f * sy / h) * camera.tan_half_y);
            const Vec3 c = world.trace({camera.eye, dir.normalized()});
            // Clamp first, so highlights do not leave jagged edges.
            sum += {std::min(c.x, 1.f), std::min(c.y, 1.f), std::min(c.z, 1.f)};
        }
        return sum * (1.f / (samples * samples));
    };

    std::atomic<int> next_row{0};
    auto work = [&] {
        for (int y; (y = next_row++) < h;)
            for (int x = 0; x < w; ++x) {
                const Vec3 c = pixel(x, y);
                unsigned char* out = &image[(static_cast<std::size_t>(y) * w + x) * 3];
                out[0] = toByte(c.x);
                out[1] = toByte(c.y);
                out[2] = toByte(c.z);
            }
    };
    std::vector<std::thread> pool;
    for (int i = 1; i < threads; ++i) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
    return image;
}

} // namespace RayTrace
