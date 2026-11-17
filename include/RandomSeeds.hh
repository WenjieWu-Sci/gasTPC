#pragma once
/// @file RandomSeeds.hh
/// @brief Strict effective seed configuration, independent of Geant4.

#include <cstdint>

class ConfigManager;

inline constexpr std::uint32_t kDefaultRootSeed = 12345;
inline constexpr const char* kIonizationSeedDerivation = "splitmix64-v1-low32(root)";

struct RandomSeeds {
    std::uint32_t root;       ///< random_seed: 1..2147483647; passed to Geant4.
    std::uint32_t ionization; ///< ionization_seed: 0..4294967295, or derived.
    bool ionizationExplicit;
};

/// One SplitMix64 mixing step from root, with unsigned modulo-2^64 arithmetic.
std::uint32_t DeriveIonizationSeed(std::uint32_t root);

/// Read the final merged keys as decimal integers (numeric strings also allowed).
/// Missing random_seed defaults to 12345; missing ionization_seed is derived.
/// Explicit malformed/out-of-range values throw; no floating-point conversion.
RandomSeeds ResolveRandomSeeds(const ConfigManager& cfg);
