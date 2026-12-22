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
    // Override the colour smoothing: weights are area / (dist² + radius²)^power.
    // The default power of 1 blends across a whole face; a higher power keeps
    // the blend local, which preserves shadows on a large face.
    void setSmoothing(float radius, float power);
    // Toggle wireframe overlay: when enabled, patch edges are drawn over the
    // shaded scene, useful for inspecting mesh density and discontinuity lines.
    void setWireframe(bool enable);
    // Draw the scene offscreen at w×h, with the current camera, and save it as a
    // NetPBM (PPM) image file.
    void saveScreenshot(const Scene& scene, const char* filename, int w, int h);
}
