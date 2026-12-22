#pragma once
#include <cstddef>
#include <cstdint>
#include <istream>
#include <optional>

// Guards against starting a solve whose n×n form-factor matrix cannot fit in
// memory, which would otherwise exhaust RAM and swap.
namespace MemoryCheck {

// Size of the form-factor matrix for n patches.
std::uint64_t formFactorBytes(std::size_t patches);

// Memory available without swapping, or nullopt if it cannot be determined
// (for example on systems without /proc/meminfo).
std::optional<std::uint64_t> availableBytes();

// Read the MemAvailable line of a /proc/meminfo-style stream.
std::optional<std::uint64_t> parseAvailableBytes(std::istream& in);

// True if `needed` fits with some headroom, or if `available` is unknown.
bool fits(std::uint64_t needed, std::optional<std::uint64_t> available);

} // namespace MemoryCheck
