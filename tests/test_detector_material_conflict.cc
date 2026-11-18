// No-event integration of pre-existing materials through DetectorConstruction.
#include "ConfigManager.hh"
#include "DetectorConstruction.hh"
#include "GasEOS.hh"
#include "G4Material.hh"
#include "G4SystemOfUnits.hh"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_detector_material_conflict FIXTURE_DIR");
        const std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        const auto file = dir / "builtin.json";
        std::ofstream(file) << "{\n\"geometry_mode\": \"builtin\",\n"
                               "\"gas\": \"Ar\",\n\"gas_pressure_bar\": 1.0,\n"
                               "\"tpc_radius_cm\": 10.0,\n\"tpc_length_cm\": 20.0,\n"
                               "\"anode_thickness_cm\": 0.1,\n\"cathode_thickness_cm\": 0.1,\n"
                               "\"field_strength_V_per_cm\": 0.0\n}\n";
        ConfigManager::Instance().LoadFile(file.string());
        const auto ar = ComputeIdealGasEOS(39.948, 1.0);
        auto* matching = new G4Material("ArGas", 18, 39.948 * g / mole,
                                        ar.rho_g_per_cm3 * (g / cm3), kStateGas,
                                        293.15 * kelvin, 1.0 * bar);
        DetectorConstruction matchingDetector;
        matchingDetector.Construct();
        std::cout << "MATCHING_PREEXISTING_ACCEPTED\n";

        const auto xe = ComputeIdealGasEOS(131.293, 1.0);
        auto* mismatched = new G4Material("XeGas", 54, 131.293 * g / mole,
                                          1.25 * xe.rho_g_per_cm3 * (g / cm3), kStateGas,
                                          293.15 * kelvin, 1.0 * bar);
        const auto other = dir / "xe.json";
        std::ofstream(other) << "{\n\"gas\": \"Xe\"\n}\n";
        ConfigManager::Instance().LoadFile(other.string());
        try {
            DetectorConstruction conflictDetector;
            conflictDetector.Construct();
        } catch (const std::runtime_error& error) {
            if (std::string(error.what()).find("GasMaterialConflict") == std::string::npos) throw;
            std::cout << "MISMATCHED_PREEXISTING_REJECTED: " << error.what() << '\n';
            return 0;
        }
        std::cerr << "FAIL: mismatched pre-existing material accepted\n";
        return 1;
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}
