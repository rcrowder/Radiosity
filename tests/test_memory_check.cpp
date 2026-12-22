// Tests for the form-factor memory check.
//
// Compile & run:  make test   (no GL dependency)

#include "memory_check.h"

#include <cstdio>
#include <sstream>

static int g_pass = 0, g_fail = 0;

#define CHECK(cond) \
    do { \
        if (cond) { ++g_pass; } \
        else { ++g_fail; \
               std::printf("  FAIL  %s:%d  %s\n", __FILE__, __LINE__, #cond); } \
    } while (0)

int main()
{
    using namespace MemoryCheck;
    constexpr std::uint64_t GB = 1000ull * 1000 * 1000;

    std::printf("\n[Form-factor matrix size]\n");
    CHECK(formFactorBytes(0) == 0);
    CHECK(formFactorBytes(1000) == 4000000);
    CHECK(formFactorBytes(95760) == 36679910400ull);   // must not overflow 32 bits

    std::printf("\n[Reading MemAvailable]\n");
    std::istringstream typical("MemTotal:  4007796 kB\nMemFree:  100 kB\nMemAvailable:  2800024 kB\n");
    CHECK(parseAvailableBytes(typical) == 2800024ull * 1024);
    std::istringstream missing("MemTotal:  4007796 kB\n");
    CHECK(!parseAvailableBytes(missing));
    std::istringstream garbled("MemAvailable:  lots\n");
    CHECK(!parseAvailableBytes(garbled));

    std::printf("\n[Deciding whether the solve fits]\n");
    CHECK(fits(2 * GB, 4 * GB));
    CHECK(!fits(37 * GB, 3 * GB));
    CHECK(!fits(3 * GB, 3 * GB));                      // leaves some headroom
    CHECK(fits(37 * GB, std::nullopt));                // unknown: do not block

    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
