#include "ppm.h"

#include <cstddef>
#include <cstdio>

namespace Ppm {

bool write(const char* filename, int w, int h, const unsigned char* rgb)
{
    std::FILE* f = std::fopen(filename, "wb");
    if (!f) {
        std::fprintf(stderr, "Cannot open '%s' for writing\n", filename);
        return false;
    }
    const std::size_t size = static_cast<std::size_t>(w) * h * 3;
    bool ok = std::fprintf(f, "P6\n%d %d\n255\n", w, h) > 0 &&
              std::fwrite(rgb, 1, size, f) == size;
    ok = std::fclose(f) == 0 && ok;
    if (!ok) std::fprintf(stderr, "Failed while writing '%s'\n", filename);
    return ok;
}

} // namespace Ppm
