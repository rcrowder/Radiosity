#include <cmath>
#include <unordered_map>
#include <array>
#include <cstring>
#include <cstdio>
#include <vector>
#define GL_GLEXT_PROTOTYPES
#include <GL/gl.h>
#include <GL/glu.h>
#include <GL/glext.h>
#include <GL/glut.h>
#include "render.h"

/*
 * OpenGL renderer with Reinhard tone-mapping + gamma correction.
 * True Gouraud shading: per-vertex colours computed by averaging the
 * radiosity of every patch that shares each vertex (Cohen et al. 1988).
 */

namespace Render {

static float tonemap(float x)
{
    x = x / (1.0f + x);
    return std::pow(x < 0.f ? 0.f : x, 1.0f / 2.2f);
}

// ---------------------------------------------------------------------------
// Vertex-radiosity interpolation — Shepard's method (1968)
//
// Reference: D. Shepard, "A two-dimensional interpolation function for
//   irregularly spaced data", Proc. 23rd ACM National Conference, 1968,
//   pp. 517–524.  DOI:10.1145/800186.810616
//
// Goal: assign a smooth radiosity colour to every mesh vertex for Gouraud
// interpolation, using the solved per-patch radiosity values.
//
// Why not simple per-patch averaging?
//   1. Triangle patches (v3 == v2) would double-count vertex 2 if iterated
//      over all 4 corners, biasing that vertex's colour toward the triangle's
//      own radiosity and sharpening shadow boundaries.
//   2. Fan-triangle outer-tip vertices (from disc-mesh polygon decomposition)
//      may belong to only one patch, so the colour would equal that patch's
//      radiosity with no blending — causing abrupt jumps across critical lines.
//
// Shepard's scattered-data interpolation:
//   Given a set of sample points {x_j} with values {B_j}, the interpolated
//   value at query point x is:
//
//     B(x) = Σ_j  w_j(x) · B_j  /  Σ_j  w_j(x)
//
//   with weights:
//
//     w_j(x) = A_j / ( ||x - x_j||²  +  ε² )
//
//   where A_j is the area of patch j and ε is a smoothing radius.
//   Multiplying by area A_j makes larger (better-sampled) patches dominate
//   and prevents tiny disc-mesh slivers from causing colour spikes.
//   The ε² term (modified Shepard, Hardy 1971) prevents division-by-zero
//   when the query vertex coincides with a patch centre, and controls the
//   spatial extent of each patch's influence.
//
// Scope: interpolation is done separately per face (patches grouped by
// face_id).  The VKey encodes position, surface normal, AND face_id, so
// corner vertices shared between two different faces are always treated as
// independent — even when the faces are co-planar and co-normal (e.g. the
// flush area light and its surrounding ceiling strips both have normal -Y
// and share 4 corner positions; without face_id in the key, whichever face
// is iterated first would claim those VKeys, and the light would render with
// ceiling radiosities instead of its own emission).
// ---------------------------------------------------------------------------
struct VKey {
    int x, y, z;       // quantised position (1/10000 units)
    int nx, ny, nz;    // quantised normal   (1/1000 — normals are unit length)
    int face_id;       // logical face index — disambiguates co-planar co-normal faces
    bool operator==(const VKey& o) const {
        return x==o.x && y==o.y && z==o.z
            && nx==o.nx && ny==o.ny && nz==o.nz
            && face_id==o.face_id;
    }
};
struct VKeyHash {
    std::size_t operator()(const VKey& k) const {
        std::size_t h = 2166136261u;
        auto mix = [&](int v){ h ^= static_cast<std::size_t>(v); h *= 16777619u; };
        mix(k.x); mix(k.y); mix(k.z);
        mix(k.nx); mix(k.ny); mix(k.nz);
        mix(k.face_id);
        return h;
    }
};

static VKey toKey(const Vec3& v, const Vec3& n, int face_id)
{
    return { static_cast<int>(std::round(v.x * 10000)),
             static_cast<int>(std::round(v.y * 10000)),
             static_cast<int>(std::round(v.z * 10000)),
             static_cast<int>(std::round(n.x * 1000)),
             static_cast<int>(std::round(n.y * 1000)),
             static_cast<int>(std::round(n.z * 1000)),
             face_id };
}

// Active smoothing settings; see setSmoothing().
static float g_smooth_eps2  = 0.04f * 0.04f;
static float g_smooth_power = 1.f;

void setSmoothing(float radius, float power)
{
    g_smooth_eps2  = radius * radius;
    g_smooth_power = power;
}

// Assign a Shepard-interpolated radiosity colour to every patch vertex.
// See the block comment above for the full algorithm derivation and references.
static std::unordered_map<VKey, Vec3, VKeyHash>
buildVertexColours(const Scene& scene)
{
    // Group patches by face for intra-face interpolation.
    std::unordered_map<int, std::vector<const Patch*>> by_face;
    by_face.reserve(32);
    for (const auto& p : scene.patches)
        by_face[p.face_id].push_back(&p);

    std::unordered_map<VKey, Vec3, VKeyHash> result;
    result.reserve(scene.patches.size() * 4);

    // ε² = (0.04)²: smoothing radius ≈ 4 % of a unit-wide face (~22 mm at
    // real Cornell scale).  Follows Hardy (1971) modified-Shepard convention
    // to avoid singularities when a vertex coincides with a patch centre.
    for (const auto& p : scene.patches) {
        // Avoid double-counting v3==v2 for triangle patches.
        bool is_tri = (p.verts[2].x == p.verts[3].x &&
                       p.verts[2].y == p.verts[3].y &&
                       p.verts[2].z == p.verts[3].z);
        int nv = is_tri ? 3 : 4;

        const auto& fps = by_face.at(p.face_id);

        for (int i = 0; i < nv; ++i) {
            VKey key = toKey(p.verts[i], p.normal, p.face_id);
            if (result.count(key)) continue; // already computed

            // Shepard (1968): B(x) = Σ w_j·B_j / Σ w_j,  w_j = A_j/(dist²+ε²)
            Vec3  wsum{};
            float wtotal = 0.f;
            for (const Patch* q : fps) {
                float dx = q->center.x - p.verts[i].x;
                float dy = q->center.y - p.verts[i].y;
                float dz = q->center.z - p.verts[i].z;
                float w  = q->area / std::pow(dx*dx + dy*dy + dz*dz + g_smooth_eps2, g_smooth_power);
                wsum.x  += q->radiosity.x * w;
                wsum.y  += q->radiosity.y * w;
                wsum.z  += q->radiosity.z * w;
                wtotal  += w;
            }
            if (wtotal > 0.f)
                result[key] = wsum * (1.f / wtotal);
        }
    }
    return result;
}

// ---------------------------------------------------------------------------

void init()
{
    glEnable(GL_DEPTH_TEST);
    glDepthFunc(GL_LESS);
    glClearColor(0.f, 0.f, 0.f, 1.f);
    glShadeModel(GL_SMOOTH);   // Gouraud interpolation across triangles
}

// Camera override (default: Cornell Box camera)
struct CamState {
    double ex=278.0/555, ey=273.0/555, ez=-800.0/555;
    double tx=278.0/555, ty=273.0/555, tz= 559.2/555;
    double ux=0., uy=1., uz=0.;
    double fov=39.3;
} g_cam;

void setCamera(float ex, float ey, float ez,
               float tx, float ty, float tz,
               float ux, float uy, float uz,
               float fov_deg)
{
    g_cam = {ex,ey,ez, tx,ty,tz, ux,uy,uz, fov_deg};
}

static bool g_wireframe = false;
void setWireframe(bool enable) { g_wireframe = enable; }

void reshape(int w, int h)
{
    if (h == 0) h = 1;
    glViewport(0, 0, w, h);

    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    gluPerspective(g_cam.fov, static_cast<double>(w) / h, 0.01, 20.0);

    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();
    gluLookAt(g_cam.ex, g_cam.ey, g_cam.ez,
              g_cam.tx, g_cam.ty, g_cam.tz,
              g_cam.ux, g_cam.uy, g_cam.uz);
}

void draw(const Scene& scene)
{
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    // Build per-vertex averaged radiosity (Gouraud colours) each frame.
    // For a static solved scene this could be cached, but the cost is trivial
    // compared to the solve itself.
    auto vc = buildVertexColours(scene);

    auto vertColour = [&](const Vec3& v, const Vec3& n, int fid) {
        auto it = vc.find(toKey(v, n, fid));
        if (it != vc.end()) {
            glColor3f(tonemap(it->second.x),
                      tonemap(it->second.y),
                      tonemap(it->second.z));
        }
    };

    // Fill mode: two triangles per quad patch.
    auto drawPatchFill = [&](const Patch& p) {
        vertColour(p.verts[0], p.normal, p.face_id); glVertex3fv(&p.verts[0].x);
        vertColour(p.verts[1], p.normal, p.face_id); glVertex3fv(&p.verts[1].x);
        vertColour(p.verts[2], p.normal, p.face_id); glVertex3fv(&p.verts[2].x);
        vertColour(p.verts[0], p.normal, p.face_id); glVertex3fv(&p.verts[0].x);
        vertColour(p.verts[2], p.normal, p.face_id); glVertex3fv(&p.verts[2].x);
        vertColour(p.verts[3], p.normal, p.face_id); glVertex3fv(&p.verts[3].x);
    };

    // Wireframe mode: draw only the true patch boundary as explicit edges
    // (GL_LINES pairs).  A triangle patch has v3==v2; that gives 3 edges.
    // A quad patch gives 4 edges.  Using GL_LINES avoids the internal
    // v0→v2 diagonal that GL_TRIANGLES+GL_LINE mode would otherwise draw
    // across every patch, including unwanted "spokes" in fan-decomposed polygons.
    auto drawPatchWire = [&](const Patch& p) {
        bool is_tri = (p.verts[2].x == p.verts[3].x &&
                       p.verts[2].y == p.verts[3].y &&
                       p.verts[2].z == p.verts[3].z);
        // Edge v0→v1
        vertColour(p.verts[0], p.normal, p.face_id); glVertex3fv(&p.verts[0].x);
        vertColour(p.verts[1], p.normal, p.face_id); glVertex3fv(&p.verts[1].x);
        // Edge v1→v2
        vertColour(p.verts[1], p.normal, p.face_id); glVertex3fv(&p.verts[1].x);
        vertColour(p.verts[2], p.normal, p.face_id); glVertex3fv(&p.verts[2].x);
        if (is_tri) {
            // Edge v2→v0 (close triangle)
            vertColour(p.verts[2], p.normal, p.face_id); glVertex3fv(&p.verts[2].x);
            vertColour(p.verts[0], p.normal, p.face_id); glVertex3fv(&p.verts[0].x);
        } else {
            // Edge v2→v3
            vertColour(p.verts[2], p.normal, p.face_id); glVertex3fv(&p.verts[2].x);
            vertColour(p.verts[3], p.normal, p.face_id); glVertex3fv(&p.verts[3].x);
            // Edge v3→v0
            vertColour(p.verts[3], p.normal, p.face_id); glVertex3fv(&p.verts[3].x);
            vertColour(p.verts[0], p.normal, p.face_id); glVertex3fv(&p.verts[0].x);
        }
    };

    const int n  = static_cast<int>(scene.patches.size());
    const int bs = scene.box_start;

    if (g_wireframe) {
        // Draw patch outlines only — no polygon-fill, no depth offset.
        glBegin(GL_LINES);
        for (int i = 0; i < n; ++i)
            drawPatchWire(scene.patches[i]);
        glEnd();
    } else {
        // Pass 1: environment geometry (floor, ceiling, walls, light).
        glBegin(GL_TRIANGLES);
        for (int i = 0; i < bs; ++i)
            drawPatchFill(scene.patches[i]);
        glEnd();

        // Pass 2: box geometry, pulled slightly toward the camera via polygon
        // offset so box sides win the depth test at the y=0 seam with the floor,
        // eliminating the z-fighting artefact that makes boxes appear to float.
        glEnable(GL_POLYGON_OFFSET_FILL);
        glPolygonOffset(-1.0f, -1.0f);
        glBegin(GL_TRIANGLES);
        for (int i = bs; i < n; ++i)
            drawPatchFill(scene.patches[i]);
        glEnd();
        glDisable(GL_POLYGON_OFFSET_FILL);
    }
}

// ---------------------------------------------------------------------------
// Screenshot: draw the scene into an offscreen framebuffer and write it to a
// binary PPM file.
//
// The window's own buffers are not read: their contents are undefined after a
// buffer swap, and the window system may replace them (e.g. on a resize) or
// leave them blank while the window is hidden.
// ---------------------------------------------------------------------------
static bool renderOffscreen(const Scene& scene, int w, int h,
                            std::vector<unsigned char>& pixels)
{
    GLint old_fbo = 0, old_viewport[4];
    glGetIntegerv(GL_FRAMEBUFFER_BINDING, &old_fbo);
    glGetIntegerv(GL_VIEWPORT, old_viewport);

    GLuint fbo = 0, rb[2] = {0, 0};               // rb: colour, depth
    glGenFramebuffers(1, &fbo);
    glGenRenderbuffers(2, rb);
    glBindFramebuffer(GL_FRAMEBUFFER, fbo);
    glBindRenderbuffer(GL_RENDERBUFFER, rb[0]);
    glRenderbufferStorage(GL_RENDERBUFFER, GL_RGB8, w, h);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_RENDERBUFFER, rb[0]);
    glBindRenderbuffer(GL_RENDERBUFFER, rb[1]);
    glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, w, h);
    glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, rb[1]);
    glBindRenderbuffer(GL_RENDERBUFFER, 0);

    const bool complete = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
    if (complete) {
        glViewport(0, 0, w, h);
        draw(scene);
        glPixelStorei(GL_PACK_ALIGNMENT, 1);      // rows are tightly packed
        glReadPixels(0, 0, w, h, GL_RGB, GL_UNSIGNED_BYTE, pixels.data());
        glPixelStorei(GL_PACK_ALIGNMENT, 4);
    }

    glBindFramebuffer(GL_FRAMEBUFFER, static_cast<GLuint>(old_fbo));
    glViewport(old_viewport[0], old_viewport[1], old_viewport[2], old_viewport[3]);
    glDeleteRenderbuffers(2, rb);
    glDeleteFramebuffers(1, &fbo);
    return complete;
}

void saveScreenshot(const Scene& scene, const char* filename, int w, int h)
{
    if (w <= 0 || h <= 0) {
        std::fprintf(stderr, "saveScreenshot: window has no size, nothing saved\n");
        return;
    }
    std::vector<unsigned char> pixels(static_cast<std::size_t>(w) * h * 3);
    if (!renderOffscreen(scene, w, h, pixels)) {
        std::fprintf(stderr, "saveScreenshot: offscreen framebuffer unavailable, nothing saved\n");
        return;
    }

    std::FILE* f = std::fopen(filename, "wb");
    if (!f) {
        std::fprintf(stderr, "saveScreenshot: cannot open '%s' for writing\n", filename);
        return;
    }
    std::fprintf(f, "P6\n%d %d\n255\n", w, h);
    // Write rows top-to-bottom (flip the bottom-left GL origin)
    for (int y = h - 1; y >= 0; --y)
        std::fwrite(&pixels[static_cast<std::size_t>(y * w * 3)], 3,
                    static_cast<std::size_t>(w), f);
    std::fclose(f);
    std::printf("Screenshot saved to '%s' (%dx%d)\n", filename, w, h);
}

} // namespace Render

