/// @file SourceDistributions.cc
/// @brief Strict cathode source validation and independent direction mapping.

#include "SourceDistributions.hh"
#include "ConfigManager.hh"

#include <cmath>
#include <stdexcept>
#include <string>

SourcePositionCm CathodeSourcePositionCm(const DriftGeometry& geometry,
                                         double epsilon_mm) {
    const double activeLength_mm = geometry.activeLength_cm * 10.0;
    if (!std::isfinite(epsilon_mm) || epsilon_mm <= 0.0 || epsilon_mm >= activeLength_mm)
        throw std::runtime_error(
            "cathode_hemisphere: source_epsilon_mm must be finite and strictly inside active gas");
    return {0.0, 0.0, geometry.cathodeZ_cm + epsilon_mm / 10.0};
}

double RequiredCathodeEpsilonMm(const ConfigManager& cfg) {
    if (!cfg.HasKey("source_epsilon_mm"))
        throw std::runtime_error("cathode_hemisphere: source_epsilon_mm is required (no default)");
    const auto raw = cfg.GetString("source_epsilon_mm");
    double epsilon = 0.0;
    std::size_t used = 0;
    try {
        epsilon = std::stod(raw, &used);
    } catch (const std::exception&) {
        throw std::runtime_error("cathode_hemisphere: invalid source_epsilon_mm='" + raw + "'");
    }
    if (used != raw.size() || !std::isfinite(epsilon))
        throw std::runtime_error("cathode_hemisphere: invalid source_epsilon_mm='" + raw + "'");
    return epsilon;
}

SourceDirection SampleCathodeHemisphereDirection(double mu, double phi) {
    if (!std::isfinite(mu) || mu < 0.0 || mu > 1.0 ||
        !std::isfinite(phi) || phi < 0.0 || phi > 2.0 * M_PI)
        throw std::runtime_error("cathode_hemisphere: require cos(theta_z) in [0,1], phi in [0,2*pi]");
    const double transverse = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    return {transverse * std::cos(phi), transverse * std::sin(phi), mu};
}
