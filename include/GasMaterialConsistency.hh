#pragma once
/// @file GasMaterialConsistency.hh
/// @brief Strict same-name material/EOS consistency checks.

#include "GasEOS.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

/// Accept at most four literal nextafter steps for text/unit conversion only.
inline bool SameMaterialNumber(double actual, double expected) {
    if (!std::isfinite(actual) || !std::isfinite(expected)) return false;
    if (actual == expected) return true;
    const double direction = actual > expected ? 1.0 : -1.0;
    for (int step = 0; step < 4; ++step) {
        expected = std::nextafter(expected,
                                  direction > 0.0
                                      ? std::numeric_limits<double>::infinity()
                                      : -std::numeric_limits<double>::infinity());
        if (expected == actual) return true;
        if (!std::isfinite(expected) ||
            (direction > 0.0 && expected > actual) ||
            (direction < 0.0 && expected < actual)) return false;
    }
    return false;
}

struct NobleGasAtom { double z, molarMass; };

inline NobleGasAtom NobleGasAtomFor(const std::string& gas) {
    if (gas == "Ne") return {10., 20.1797};
    if (gas == "Ar") return {18., 39.948};
    if (gas == "Xe") return {54., 131.293};
    throw std::runtime_error("GasMaterialConflict: unsupported gas '" + gas + "'");
}

/// Different names are legacy-compatible. A same-name ArGas/XeGas must satisfy
/// the requested pure-gas identity and every physical property exactly up to
/// the tiny representation rule above; mismatches throw with both values.
inline void RequireMaterialConsistentWithEOS(const G4Material& material,
                                             const std::string& gasName,
                                             double pressure_bar) {
    const auto [z, a] = NobleGasAtomFor(gasName);
    const std::string expectedName = gasName + "Gas";
    if (material.GetName() != expectedName) return;
    const auto eos = ComputeIdealGasEOS(a, pressure_bar, 293.15, 1.0);
    // GetA() is the NIST element mass, while GetMassOfMolecule() retains the
    // constructor's A. Check both without creating any reference material.
    const auto* expectedElement = G4NistManager::Instance()->FindOrBuildElement(G4lrint(z));
    auto fail = [&](const std::string& field, double actual, double expected) {
        std::ostringstream message;
        message << std::setprecision(17)
                << "GasMaterialConflict: " << expectedName << ' ' << field
                << " mismatch: actual=" << actual << " expected=" << expected;
        throw std::runtime_error(message.str());
    };
    if (material.GetNumberOfElements() != 1)
        fail("element_count", material.GetNumberOfElements(), 1.0);
    if (material.GetZ() != z) fail("Z", material.GetZ(), z);
    if (!SameMaterialNumber(material.GetA(), expectedElement->GetA()))
        fail("A_isotope", material.GetA(), expectedElement->GetA());
    if (!SameMaterialNumber(material.GetMassOfMolecule(), a * g / mole / CLHEP::Avogadro))
        fail("A_g_per_mol", material.GetMassOfMolecule() * CLHEP::Avogadro / (g / mole), a);
    if (!SameMaterialNumber(material.GetDensity(), eos.rho_g_per_cm3 * (g / cm3)))
        fail("rho_g_per_cm3", material.GetDensity() / (g / cm3), eos.rho_g_per_cm3);
    if (!SameMaterialNumber(material.GetTemperature(), 293.15 * kelvin))
        fail("temperature_K", material.GetTemperature() / kelvin, 293.15);
    if (!SameMaterialNumber(material.GetPressure(), pressure_bar * bar))
        fail("pressure_bar", material.GetPressure() / bar, pressure_bar);
}
