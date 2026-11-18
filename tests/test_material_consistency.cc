// No-event regression for same-name GDML/material EOS consistency.
#include "GasMaterialConsistency.hh"
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
template <class F> void Reject(F action, const std::string& field) {
    try { action(); } catch (const std::runtime_error& e) {
        Check(std::string(e.what()).find(field) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("Expected rejection containing " + field);
}
G4Material* Material(const char* name, double z, double a, double rho,
                     double temperature, double pressure) {
    return new G4Material(name, z, a * g / mole, rho * (g / cm3),
                          kStateGas, temperature * kelvin, pressure * bar);
}
} // namespace

int main() {
    try {
        const auto ar = ComputeIdealGasEOS(39.948, 1.0);
        const auto xe = ComputeIdealGasEOS(131.293, 1.0);
        auto* goodAr = Material("ArGas", 18, 39.948, ar.rho_g_per_cm3, 293.15, 1.0);
        RequireMaterialConsistentWithEOS(*goodAr, "Ar", 1.0);
        ++checks;
        auto* goodXe = Material("XeGas", 54, 131.293, xe.rho_g_per_cm3, 293.15, 1.0);
        RequireMaterialConsistentWithEOS(*goodXe, "Xe", 1.0);
        ++checks;
        auto* goodAr10 = Material("ArGas", 18, 39.948,
                                  ComputeIdealGasEOS(39.948, 10.0).rho_g_per_cm3, 293.15, 10.0);
        RequireMaterialConsistentWithEOS(*goodAr10, "Ar", 10.0);
        ++checks;
        auto* legacy = Material("XenonGas", 54, 131.293, 5.458e-3, 293.15, 1.01325);
        RequireMaterialConsistentWithEOS(*legacy, "Xe", 1.0); // Different name is legacy-compatible.
        ++checks;
        auto* oneUlp = Material("ArGas", 18, 39.948,
                                std::nextafter(ar.rho_g_per_cm3, 1.0), 293.15, 1.0);
        RequireMaterialConsistentWithEOS(*oneUlp, "Ar", 1.0);
        ++checks;

        Check(SameMaterialNumber(ar.rho_g_per_cm3, ar.rho_g_per_cm3), "exact representation equality");
        double above = ar.rho_g_per_cm3, below = above;
        for (int step = 1; step <= 5; ++step) {
            above = std::nextafter(above, std::numeric_limits<double>::infinity());
            below = std::nextafter(below, -std::numeric_limits<double>::infinity());
            Check(SameMaterialNumber(above, ar.rho_g_per_cm3) == (step <= 4),
                  "above expected ULP boundary step " + std::to_string(step));
            Check(SameMaterialNumber(below, ar.rho_g_per_cm3) == (step <= 4),
                  "below expected ULP boundary step " + std::to_string(step));
        }
        Check(!SameMaterialNumber(std::numeric_limits<double>::quiet_NaN(), ar.rho_g_per_cm3),
              "NaN rejected");
        Check(!SameMaterialNumber(std::numeric_limits<double>::infinity(), ar.rho_g_per_cm3),
              "infinity rejected");

        auto* badZ = Material("ArGas", 17, 39.948, ar.rho_g_per_cm3, 293.15, 1.0);
        Reject([&] { RequireMaterialConsistentWithEOS(*badZ, "Ar", 1.0); }, "Z mismatch");
        auto* badA = Material("ArGas", 18, 39.0, ar.rho_g_per_cm3, 293.15, 1.0);
        Reject([&] { RequireMaterialConsistentWithEOS(*badA, "Ar", 1.0); }, "A_g_per_mol");
        auto* badRho = Material("ArGas", 18, 39.948, ar.rho_g_per_cm3 * 1.000001, 293.15, 1.0);
        Reject([&] { RequireMaterialConsistentWithEOS(*badRho, "Ar", 1.0); }, "rho_g_per_cm3");
        auto* badTemp = Material("ArGas", 18, 39.948, ar.rho_g_per_cm3, 293.16, 1.0);
        Reject([&] { RequireMaterialConsistentWithEOS(*badTemp, "Ar", 1.0); }, "temperature_K");
        auto* badPressure = Material("ArGas", 18, 39.948, ar.rho_g_per_cm3, 293.15, 1.01325);
        Reject([&] { RequireMaterialConsistentWithEOS(*badPressure, "Ar", 1.0); }, "pressure_bar");
        auto* tinyPhysicalMismatch = Material("ArGas", 18, 39.948,
                                               ar.rho_g_per_cm3 * (1.0 + 1e-12), 293.15, 1.0);
        Reject([&] { RequireMaterialConsistentWithEOS(*tinyPhysicalMismatch, "Ar", 1.0); }, "rho_g_per_cm3");
        Reject([&] { RequireMaterialConsistentWithEOS(*goodAr, "Ar", 10.0); }, "rho_g_per_cm3");
        Reject([&] { RequireMaterialConsistentWithEOS(*goodAr, "Ar", 0.0); }, "positive");
        Reject([&] { RequireMaterialConsistentWithEOS(*goodAr, "SF6", 1.0); }, "unsupported gas");
        for (auto* material : {goodAr, goodXe, goodAr10, legacy, oneUlp, badZ, badA, badRho,
                               badTemp, badPressure, tinyPhysicalMismatch}) delete material;
        std::cout << "PASS: " << checks << " checks; same-name match/mismatch, different-name compatibility, "
                     "Z/A/rho/T/P rejection and literal 4/5-ULP boundaries\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
