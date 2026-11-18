#pragma once
/// @file GasEOS.hh
/// @brief Approved nominal Z=1 ideal-gas EOS, independent of Geant4.

#include <cmath>
#include <stdexcept>

struct IdealGasEOS {
    double rho_g_per_cm3;
    double numberDensity_per_cm3;
};

/// M is g/mol, pressure is absolute bar, T is K, Z is dimensionless.
/// Constants mirror the adopted NIST CODATA values in reference_values.json.
inline IdealGasEOS ComputeIdealGasEOS(double molarMass_g_per_mol,
                                      double pressure_bar,
                                      double temperature_K = 293.15,
                                      double compressibility_Z = 1.0) {
    if (!std::isfinite(molarMass_g_per_mol) || molarMass_g_per_mol <= 0.0 ||
        !std::isfinite(pressure_bar) || pressure_bar <= 0.0 ||
        !std::isfinite(temperature_K) || temperature_K <= 0.0 ||
        !std::isfinite(compressibility_Z) || compressibility_Z <= 0.0)
        throw std::runtime_error("IdealGasEOS: require finite positive M, P, T and Z");
    constexpr double kBoltzmann_J_per_K = 1.380649e-23;
    constexpr double kAvogadro_per_mol = 6.02214076e23;
    constexpr double kBar_Pa = 100000.0;
    const double pressure_Pa = pressure_bar * kBar_Pa;
    const double gasConstant = kBoltzmann_J_per_K * kAvogadro_per_mol;
    const double molarMass_kg_per_mol = molarMass_g_per_mol / 1000.0;
    const double rho_kg_per_m3 = pressure_Pa * molarMass_kg_per_mol /
        (compressibility_Z * gasConstant * temperature_K);
    const double rho_g_per_cm3 = rho_kg_per_m3 / 1000.0;
    const double numberDensity = pressure_Pa /
        (compressibility_Z * kBoltzmann_J_per_K * temperature_K) / 1.0e6;
    if (!std::isfinite(rho_g_per_cm3) || rho_g_per_cm3 <= 0.0 ||
        !std::isfinite(numberDensity) || numberDensity <= 0.0)
        throw std::runtime_error("IdealGasEOS: non-finite derived density");
    return {rho_g_per_cm3, numberDensity};
}
