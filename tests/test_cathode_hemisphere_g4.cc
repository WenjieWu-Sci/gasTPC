// No-event G4 RNG/configuration checks for cathode_hemisphere.
#include "ConfigManager.hh"
#include "IonizationModel.hh"
#include "PrimaryGeneratorAction.hh"
#include "PhysicsList.hh"
#include "SourceDistributions.hh"
#include "G4RunManager.hh"
#include "Randomize.hh"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
template <class F> void Reject(F action, const std::string& text) {
    try { action(); } catch (const std::runtime_error& e) {
        Check(std::string(e.what()).find(text) != std::string::npos, e.what());
        return;
    }
    throw std::runtime_error("Expected rejection containing " + text);
}
std::vector<SourceDirection> Directions(long seed, int count) {
    G4Random::setTheSeed(seed);
    std::vector<SourceDirection> result;
    for (int i = 0; i < count; ++i)
        result.push_back(SampleCathodeHemisphereDirection(G4UniformRand(), 2.0 * M_PI * G4UniformRand()));
    return result;
}
void Write(const std::filesystem::path& file, const std::string& body) {
    std::ofstream out(file);
    out << body;
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_cathode_hemisphere_g4 FIXTURE_DIR");
        const std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        G4RunManager runManager;
        runManager.SetUserInitialization(new PhysicsList());
        const auto a = Directions(12345, 64), b = Directions(12345, 64);
        Check(a.size() == b.size(), "G4 replay sizes");
        for (std::size_t i = 0; i < a.size(); ++i)
            Check(a[i].x == b[i].x && a[i].y == b[i].y && a[i].z == b[i].z,
                  "G4 same-seed direction replay");
        const auto different = Directions(54321, 64);
        bool nondegenerate = false;
        for (std::size_t i = 0; i < a.size(); ++i)
            if (a[i].x != different[i].x || a[i].y != different[i].y || a[i].z != different[i].z)
                nondegenerate = true;
        Check(nondegenerate, "G4 different-seed nondegenerate directions");
        std::cout << "G4 engine=" << G4Random::getTheEngine()->name() << "\n";

        auto& cfg = ConfigManager::Instance();
        Write(dir / "missing.json", "{\n\"source_mode\": \"cathode_hemisphere\"\n}\n");
        cfg.LoadFile((dir / "missing.json").string());
        Reject([] { PrimaryGeneratorAction missing; }, "source_epsilon_mm");
        Write(dir / "zero.json", "{\n\"source_epsilon_mm\": 0.0\n}\n");
        cfg.LoadFile((dir / "zero.json").string());
        Reject([] { PrimaryGeneratorAction invalid; }, "strictly inside");
        Write(dir / "edge.json", "{\n\"source_epsilon_mm\": 198.0\n}\n");
        cfg.LoadFile((dir / "edge.json").string());
        Reject([] { PrimaryGeneratorAction invalid; }, "strictly inside");
        Write(dir / "unknown.json", "{\n\"source_epsilon_mm\": 1.0,\n\"source_mode\": \"unknown\"\n}\n");
        cfg.LoadFile((dir / "unknown.json").string());
        Reject([] { PrimaryGeneratorAction invalid; }, "unknown source_mode");
        Write(dir / "valid.json", "{\n\"source_mode\": \"cathode_hemisphere\",\n\"source_epsilon_mm\": 1.0,\n\"particle\": \"alpha\"\n}\n");
        cfg.LoadFile((dir / "valid.json").string());
        PrimaryGeneratorAction valid;
        ++checks;
        for (const auto& mode : {"fixed", "cone", "slit"}) {
            Write(dir / "mode.json", "{\n\"source_mode\": \"" + std::string(mode) + "\"\n}\n");
            cfg.LoadFile((dir / "mode.json").string());
            PrimaryGeneratorAction legacy;
            ++checks;
        }

        auto gas = GasPropertiesFactory::GetGas("Ar");
        IonizationModel first(gas, 777), second(gas, 777);
        const std::vector<double> eion{2000.0 * gas.wValue}, drift{0.0};
        const auto before = first.ComputeEventElectrons(eion, drift);
        const auto expected = second.ComputeEventElectrons(eion, drift);
        (void)Directions(24680, 1000);
        const auto after = first.ComputeEventElectrons(eion, drift);
        const auto expectedAfter = second.ComputeEventElectrons(eion, drift);
        Check(before.primary == expected.primary && after.primary == expectedAfter.primary &&
              before.surviving == expected.surviving && after.surviving == expectedAfter.surviving,
              "G4 direction draws do not advance the private ionization stream");
        std::cout << "PASS: " << checks << " checks; G4 replay/isolation, epsilon and source_mode boundaries, legacy modes\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
