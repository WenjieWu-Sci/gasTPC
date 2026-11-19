#pragma once
/// @file SourceDistributions.hh
/// @brief Cathode-centered source position and +Z hemisphere mapping.

#include "DriftGeometry.hh"

class ConfigManager;

struct SourcePositionCm {
    double x, y, z;
};

struct SourceDirection {
    double x, y, z;
};

/// Explicitly required epsilon in mm, strictly inside the active gas length.
double RequiredCathodeEpsilonMm(const ConfigManager& cfg);

/// Return (0,0,cathodeZ+epsilon/10), rejecting boundary/outside epsilon.
SourcePositionCm CathodeSourcePositionCm(const DriftGeometry& geometry,
                                         double epsilon_mm);

/// Map mu=cos(theta_z) in [0,1] and phi in [0,2*pi] to a unit direction.
SourceDirection SampleCathodeHemisphereDirection(double mu, double phi);
