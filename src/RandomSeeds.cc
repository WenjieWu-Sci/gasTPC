/// @file RandomSeeds.cc
/// @brief Portable integer parsing and versioned ionization seed derivation.

#include "RandomSeeds.hh"
#include "ConfigManager.hh"

#include <charconv>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {
std::uint32_t ReadSeed(const ConfigManager& cfg, const std::string& key,
                       std::uint32_t minimum, std::uint32_t maximum) {
    const auto raw = cfg.GetString(key);
    std::uint32_t value = 0;
    const auto result = std::from_chars(raw.data(), raw.data() + raw.size(), value, 10);
    if (raw.empty() || result.ec != std::errc{} || result.ptr != raw.data() + raw.size() ||
        value < minimum || value > maximum)
        throw std::runtime_error(key + "='" + raw + "' must be a decimal integer in [" +
                                 std::to_string(minimum) + "," + std::to_string(maximum) + "]");
    return value;
}
} // namespace

std::uint32_t DeriveIonizationSeed(std::uint32_t root) {
    std::uint64_t z = std::uint64_t{root} + UINT64_C(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    z ^= z >> 31;
    return static_cast<std::uint32_t>(z);
}

RandomSeeds ResolveRandomSeeds(const ConfigManager& cfg) {
    const auto root = cfg.HasKey("random_seed")
        ? ReadSeed(cfg, "random_seed", 1, UINT32_C(2147483647)) : kDefaultRootSeed;
    const bool explicitIonization = cfg.HasKey("ionization_seed");
    const auto ionization = explicitIonization
        ? ReadSeed(cfg, "ionization_seed", 0, UINT32_MAX) : DeriveIonizationSeed(root);
    return {root, ionization, explicitIonization};
}
