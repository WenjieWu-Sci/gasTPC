/// @file DriftGeometry.cc
/// @brief Validated active-surface geometry shared by detector and stepping.

#include "DriftGeometry.hh"
#include "ConfigManager.hh"

#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
double ReadNumber(const ConfigManager& cfg, const std::string& key, double fallback) {
    if (!cfg.HasKey(key)) return fallback;
    const auto raw = cfg.GetString(key);
    double value = 0.0;
    std::size_t used = 0;
    try {
        value = std::stod(raw, &used);
    } catch (const std::exception&) {
        throw std::runtime_error("DriftGeometry: invalid numeric config " + key + "='" + raw + "'");
    }
    if (used != raw.size() || !std::isfinite(value))
        throw std::runtime_error("DriftGeometry: invalid numeric config " + key + "='" + raw + "'");
    return value;
}
} // namespace

DriftGeometry MakeVerifiedDriftGeometry(double cathodeZ_cm, double anodeZ_cm) {
    if (!std::isfinite(cathodeZ_cm) || !std::isfinite(anodeZ_cm) || !(anodeZ_cm > cathodeZ_cm))
        throw std::runtime_error("DriftGeometry: require finite anode_active_z > cathode_active_z");
    return {cathodeZ_cm, anodeZ_cm, anodeZ_cm - cathodeZ_cm};
}

DriftGeometry MakeBuiltinDriftGeometry(double fullLength_cm,
                                       double anodeThickness_cm,
                                       double cathodeThickness_cm) {
    if (!std::isfinite(fullLength_cm) || fullLength_cm <= 0.0 ||
        !std::isfinite(anodeThickness_cm) || anodeThickness_cm < 0.0 ||
        !std::isfinite(cathodeThickness_cm) || cathodeThickness_cm < 0.0 ||
        anodeThickness_cm + cathodeThickness_cm >= fullLength_cm)
        throw std::runtime_error("DriftGeometry: electrode thickness leaves no active gas length");
    const double half = fullLength_cm / 2.0;
    return MakeVerifiedDriftGeometry(-half + cathodeThickness_cm,
                                     half - anodeThickness_cm);
}

DriftGeometry DriftGeometryFromConfig(const ConfigManager& cfg) {
    const auto mode = cfg.GetString("geometry_mode", "builtin");
    if (mode == "gdml") {
        if (!cfg.HasKey("cathode_active_z_cm") || !cfg.HasKey("anode_active_z_cm"))
            throw std::runtime_error(
                "DriftGeometry: GDML requires explicit cathode_active_z_cm and anode_active_z_cm");
        return MakeVerifiedDriftGeometry(ReadNumber(cfg, "cathode_active_z_cm", 0.0),
                                         ReadNumber(cfg, "anode_active_z_cm", 0.0));
    }
    if (mode != "builtin")
        throw std::runtime_error("DriftGeometry: unsupported geometry_mode='" + mode + "'");
    return MakeBuiltinDriftGeometry(ReadNumber(cfg, "tpc_length_cm", 20.0),
                                    ReadNumber(cfg, "anode_thickness_cm", 0.1),
                                    ReadNumber(cfg, "cathode_thickness_cm", 0.1));
}

double DriftDistanceToAnode(double hitZ_cm, const DriftGeometry& geometry) {
    if (!std::isfinite(hitZ_cm))
        throw std::runtime_error("DriftGeometry: non-finite hit Z");
    const double drift = geometry.anodeZ_cm - hitZ_cm;
    if (!std::isfinite(drift) || drift < 0.0 || drift > geometry.activeLength_cm) {
        std::ostringstream msg;
        msg << std::setprecision(17) << "DriftGeometry: hit z=" << hitZ_cm
            << " cm outside [" << geometry.cathodeZ_cm << "," << geometry.anodeZ_cm << "]";
        throw std::runtime_error(msg.str());
    }
    return drift;
}
