#pragma once

#include "scene.h"

namespace Render {
    void init();
    void reshape(int w, int h);
    void draw(const Scene& scene);
    // Override the camera used by reshape().
    // eye/target/up in scene units; fov in degrees.
    void setCamera(float ex, float ey, float ez,
                   float tx, float ty, float tz,
                   float ux, float uy, float uz,
                   float fov_deg);
    // Toggle wireframe overlay: when enabled, patch edges are drawn over the
    // shaded scene, useful for inspecting mesh density and discontinuity lines.
    void setWireframe(bool enable);
    // Save the current framebuffer as a NetPBM (PPM) image file.
    void saveScreenshot(const char* filename, int w, int h);
}
