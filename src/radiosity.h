#pragma once

#include "scene.h"
#include <vector>

namespace Radiosity {
    /*
     * Progressive Refinement Radiosity (Cohen et al. 1988).
     * F is the flat N×N form-factor matrix from Hemicube::computeFormFactors().
     * Returns true once the largest unshot energy drops below threshold, or
     * false (with a warning on stderr) if maxIters shots were not enough.
     */
    bool solve(Scene& scene, const std::vector<float>& F,
               int maxIters = 100000, float threshold = 1e-4f);
}
