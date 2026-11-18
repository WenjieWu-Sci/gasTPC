#pragma once
/// @file DriftGeometry.hh
/// @brief Cathode -Z / anode +Z active-surface drift coordinates (cm).

class ConfigManager;

struct DriftGeometry {
    double cathodeZ_cm;
    double anodeZ_cm;
    double activeLength_cm;
};

/// Built-in cylinder: electrodes are inside the full cylinder at both ends.
DriftGeometry MakeBuiltinDriftGeometry(double fullLength_cm,
                                       double anodeThickness_cm,
                                       double cathodeThickness_cm);

/// GDML requires these world-Z gas-side surfaces explicitly; no cylinder fallback.
DriftGeometry MakeVerifiedDriftGeometry(double cathodeZ_cm, double anodeZ_cm);

/// Select built-in derivation or mandatory GDML active-surface keys.
DriftGeometry DriftGeometryFromConfig(const ConfigManager& cfg);

/// Return anodeZ-zHit, requiring exactly 0 <= drift <= activeLength_cm.
double DriftDistanceToAnode(double hitZ_cm, const DriftGeometry& geometry);
