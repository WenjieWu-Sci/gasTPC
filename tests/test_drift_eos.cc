// Pure C++ EOS and active-surface geometry checks; no Geant4 events.
#include "ConfigManager.hh"
#include "DriftGeometry.hh"
#include "GasEOS.hh"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
void Near(double value, double expected, double relative, const std::string& label) {
    Check(std::isfinite(value) && std::abs(value - expected) <= relative * std::abs(expected),
          label + " value=" + std::to_string(value) + " expected=" + std::to_string(expected));
}
template <class F> void Reject(F action, const std::string& text) {
    try { action(); } catch (const std::runtime_error& e) {
        Check(std::string(e.what()).find(text) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("Expected rejection containing " + text);
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_drift_eos FIXTURE_DIR");
        const std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        const auto ar1 = ComputeIdealGasEOS(39.948, 1.0);
        const auto ar10 = ComputeIdealGasEOS(39.948, 10.0);
        const auto xe1 = ComputeIdealGasEOS(131.293, 1.0);
        const auto xe10 = ComputeIdealGasEOS(131.293, 10.0);
        Near(ar1.rho_g_per_cm3, 0.00163896982407, 5e-12, "Ar 1 bar rho");
        Near(ar10.rho_g_per_cm3, 0.0163896982407, 5e-12, "Ar 10 bar rho");
        Near(xe1.rho_g_per_cm3, 0.0053866342523, 5e-12, "Xe 1 bar rho");
        Near(xe10.rho_g_per_cm3, 0.053866342523, 5e-12, "Xe 10 bar rho");
        Near(ar1.numberDensity_per_cm3, 2.4707387058e19, 5e-12, "Ar 1 bar N");
        Near(ar10.numberDensity_per_cm3, 2.4707387058e20, 5e-12, "Ar 10 bar N");
        Near(xe1.numberDensity_per_cm3, ar1.numberDensity_per_cm3, 1e-15, "same ideal N");
        Near(ar10.rho_g_per_cm3, 10 * ar1.rho_g_per_cm3, 1e-15, "ideal pressure scaling");
        Reject([] { ComputeIdealGasEOS(39.948, 0.0); }, "positive");
        Reject([] { ComputeIdealGasEOS(39.948, -1.0); }, "positive");
        Reject([] { ComputeIdealGasEOS(0.0, 1.0); }, "positive");
        Reject([] { ComputeIdealGasEOS(39.948, 1.0, 0.0); }, "positive");
        Reject([] { ComputeIdealGasEOS(39.948, 1.0, 293.15, 0.0); }, "positive");
        Reject([] { ComputeIdealGasEOS(39.948, std::numeric_limits<double>::quiet_NaN()); }, "positive");

        const auto g = MakeBuiltinDriftGeometry(20.0, 0.1, 0.1);
        Near(g.cathodeZ_cm, -9.9, 1e-15, "cathode gas surface");
        Near(g.anodeZ_cm, 9.9, 1e-15, "anode gas surface");
        Near(g.activeLength_cm, 19.8, 1e-15, "active L");
        Near(DriftDistanceToAnode(g.cathodeZ_cm, g), 19.8, 1e-15, "cathode drift");
        Near(DriftDistanceToAnode(0.0, g), 9.9, 1e-15, "center drift");
        Near(DriftDistanceToAnode(g.anodeZ_cm, g), 0.0, 1e-15, "anode drift");
        Reject([&] { DriftDistanceToAnode(g.cathodeZ_cm - 1e-8, g); }, "outside");
        Reject([&] { DriftDistanceToAnode(g.anodeZ_cm + 1e-8, g); }, "outside");
        Reject([&] { DriftDistanceToAnode(std::numeric_limits<double>::quiet_NaN(), g); }, "finite");
        Reject([] { MakeBuiltinDriftGeometry(20.0, 10.0, 10.0); }, "no active");
        Reject([] { MakeBuiltinDriftGeometry(20.0, -0.1, 0.1); }, "no active");
        Reject([] { MakeBuiltinDriftGeometry(0.0, 0.1, 0.1); }, "no active");
        const auto small = MakeBuiltinDriftGeometry(13.0, 0.1, 0.1);
        Near(small.activeLength_cm, 12.8, 1e-15, "13 cm active L");
        Near(small.anodeZ_cm, 6.4, 1e-15, "13 cm anode surface");

        const auto missing = dir / "gdml-missing.json";
        std::ofstream(missing) << "{\n\"geometry_mode\": \"gdml\"\n}\n";
        ConfigManager cfg;
        cfg.LoadFile(missing.string());
        Reject([&] { DriftGeometryFromConfig(cfg); }, "requires explicit");
        const auto valid = dir / "gdml-valid.json";
        std::ofstream(valid) << "{\n\"geometry_mode\": \"gdml\",\n"
                                "\"cathode_active_z_cm\": -9.9,\n"
                                "\"anode_active_z_cm\": 9.9\n}\n";
        ConfigManager good;
        good.LoadFile(valid.string());
        const auto gdml = DriftGeometryFromConfig(good);
        Near(gdml.activeLength_cm, 19.8, 1e-15, "GDML explicit active L");
        Near(DriftDistanceToAnode(0.0, gdml), 9.9, 1e-15, "GDML center drift");
        const auto reversed = dir / "gdml-reversed.json";
        std::ofstream(reversed) << "{\n\"geometry_mode\": \"gdml\",\n"
                                   "\"cathode_active_z_cm\": 9.9,\n"
                                   "\"anode_active_z_cm\": -9.9\n}\n";
        ConfigManager bad;
        bad.LoadFile(reversed.string());
        Reject([&] { DriftGeometryFromConfig(bad); }, "anode_active_z");
        const auto malformed = dir / "gdml-malformed.json";
        std::ofstream(malformed) << "{\n\"geometry_mode\": \"gdml\",\n"
                                    "\"cathode_active_z_cm\": -9.9,\n"
                                    "\"anode_active_z_cm\": \"oops\"\n}\n";
        ConfigManager badNumber;
        badNumber.LoadFile(malformed.string());
        Reject([&] { DriftGeometryFromConfig(badNumber); }, "invalid numeric");
        const auto unsupported = dir / "unsupported.json";
        std::ofstream(unsupported) << "{\n\"geometry_mode\": \"other\"\n}\n";
        ConfigManager other;
        other.LoadFile(unsupported.string());
        Reject([&] { DriftGeometryFromConfig(other); }, "unsupported");
        const auto builtIn = dir / "builtin.json";
        std::ofstream(builtIn) << "{\n\"geometry_mode\": \"builtin\",\n"
                                  "\"tpc_length_cm\": 20.0,\n"
                                  "\"anode_thickness_cm\": 0.1,\n"
                                  "\"cathode_thickness_cm\": 0.1,\n"
                                  "\"anode_active_z_cm\": 999.0\n}\n";
        ConfigManager builtinCfg;
        builtinCfg.LoadFile(builtIn.string());
        Near(DriftGeometryFromConfig(builtinCfg).anodeZ_cm, 9.9, 1e-15,
             "builtin derives rather than reusing GDML/default keys");

        std::cout << "PASS: " << checks << " checks; ideal EOS reference rho/N, active surfaces, "
                     "endpoint/bounds, GDML explicit-config rejection\n";
        std::cout << "Ar 1/10 bar rho=" << ar1.rho_g_per_cm3 << "/" << ar10.rho_g_per_cm3
                  << "; Xe 1/10 bar rho=" << xe1.rho_g_per_cm3 << "/" << xe10.rho_g_per_cm3
                  << " g/cm3\n";
        std::cout << "builtin default active_z=[" << g.cathodeZ_cm << ',' << g.anodeZ_cm
                  << "] cm, active_L=" << g.activeLength_cm << " cm\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
