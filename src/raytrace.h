#pragma once
#include "scene.h"

#include <vector>

// ---------------------------------------------------------------------------
// A small Whitted-style ray tracer: one shadow-casting key light, tinted
// mirror reflection, and triangle meshes in a bounding-box tree.
// It runs on the CPU and needs no OpenGL context.
// ---------------------------------------------------------------------------
namespace RayTrace {

struct Ray { Vec3 origin, dir; };                  // dir must be unit length

struct Hit {
    float t{0.f};
    int   triangle{-1};                            // -1 = nothing was hit
};

struct Material {
    Vec3 diffuse;
    Vec3 reflect;                                  // mirror tint; zero = matte
    bool  fill_lit{false};                         // also lit by World::fills
    Vec3  specular{};                              // highlight colour (Blinn-Phong)
    float shininess{1.f};
    Vec3  glow{};                                  // added everywhere, even in shadow
    // Optional solid textures, as functions of position: `texture` replaces
    // `diffuse`, and the slope of `relief` tilts the normal (bump mapping).
    Vec3  (*texture)(const Vec3&){nullptr};
    float (*relief)(const Vec3&){nullptr};
};

struct PointLight { Vec3 position, colour; };      // no falloff with distance
struct FillLight  { Vec3 direction, colour; };     // unit, towards light; no shadows

struct Camera {
    Vec3  eye, forward, up;                        // orthonormal forward and up
    float tan_half_x, tan_half_y;                  // half the view size at distance 1
};

class World {
public:
    PointLight             key;
    std::vector<FillLight> fills;
    Vec3                   ambient, background;

    int  addMaterial(const Material& m);           // returns its index
    void addTriangle(Vec3 a, Vec3 b, Vec3 c, int material);

    // Build the bounding-box tree.  Without it, queries test every triangle.
    void build();

    Hit  intersect(const Ray& ray) const;
    bool occluded(const Ray& ray, float distance) const;
    Vec3 trace(const Ray& ray, int bounces = 6) const;

private:
    struct Triangle { Vec3 a, e1, e2, normal; int material; };
    // Leaves have count > 0 and hold order_[first, first + count).
    // Inner nodes have count == 0, and children at `first` and `first + 1`.
    struct Node { Vec3 lo, hi; int first, count; };

    std::vector<Material> materials_;
    std::vector<Triangle> triangles_;
    std::vector<int>      order_;
    std::vector<Node>     nodes_;

    void split(int node);
    Vec3 shade(const Ray& ray, const Hit& hit, int bounces) const;
    template <class Visit> void visit(const Ray& ray, const float& limit, Visit&& v) const;
};

// Render w×h RGB bytes, top row first, with samples×samples rays per pixel.
std::vector<unsigned char> render(const World& world, const Camera& camera,
                                  int w, int h, int samples, int threads);

} // namespace RayTrace
