#include "memory_check.h"

#include <fstream>
#include <sstream>
#include <string>

namespace MemoryCheck {

std::uint64_t formFactorBytes(std::size_t patches)
{
    return static_cast<std::uint64_t>(patches) * patches * sizeof(float);
}

std::optional<std::uint64_t> parseAvailableBytes(std::istream& in)
{
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream fields(line);
        std::string   key;
        std::uint64_t kib = 0;
        if (fields >> key && key == "MemAvailable:") {
            if (fields >> kib) return kib * 1024;
            return std::nullopt;
        }
    }
    return std::nullopt;
}

std::optional<std::uint64_t> availableBytes()
{
    std::ifstream meminfo("/proc/meminfo");
    return parseAvailableBytes(meminfo);
}

bool fits(std::uint64_t needed, std::optional<std::uint64_t> available)
{
    // Keep a tenth free for the mesh, the GL driver and everything else.
    return !available || needed <= *available - *available / 10;
}

} // namespace MemoryCheck
