// No-event G4 configuration/RNG tests for bb0nu.
#include "ConfigManager.hh"
#include "DoubleBetaGenerator.hh"
#include "IonizationModel.hh"
#include "PhysicsList.hh"
#include "PrimaryGeneratorAction.hh"
#include "G4RunManager.hh"
#include "Randomize.hh"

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
std::vector<DoubleBetaCandidate> Accepted(long seed) {
    G4Random::setTheSeed(seed);
    DoubleBetaGenerator generator("Xe136", 256);
    return generator.SampleAccepted([] { return G4UniformRand(); });
}
void Write(const std::filesystem::path& file, const std::string& text) {
    std::ofstream out(file);
    out << text;
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_double_beta_g4 FIXTURE_DIR");
        const std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        G4RunManager runManager;
        runManager.SetUserInitialization(new PhysicsList());
        const auto a = Accepted(12345), b = Accepted(12345);
        Check(a.size() == b.size(), "G4 complete-candidate replay count");
        for (std::size_t i = 0; i < a.size(); ++i) {
            Check(a[i].candidateId == b[i].candidateId && a[i].accepted == b[i].accepted &&
                  a[i].kinematics.T1_keV == b[i].kinematics.T1_keV &&
                  a[i].kinematics.u == b[i].kinematics.u &&
                  a[i].direction1.z == b[i].direction1.z && a[i].direction2.z == b[i].direction2.z,
                  "G4 complete-candidate replay");
        }
        const auto different = Accepted(54321);
        bool nondegenerate = a.size() != different.size();
        if (!nondegenerate && !a.empty() && !different.empty())
            nondegenerate = a.back().kinematics.T1_keV != different.back().kinematics.T1_keV;
        Check(nondegenerate, "G4 different seed complete-candidate difference");
        std::cout << "G4 engine=" << G4Random::getTheEngine()->name() << "\n";

        auto& cfg = ConfigManager::Instance();
        Write(dir / "missing.json", "{\n\"source_mode\": \"bb0nu\",\n\"source_epsilon_mm\": 1.0\n}\n");
        cfg.LoadFile((dir / "missing.json").string());
        Reject([] { PrimaryGeneratorAction missing; }, "bb_isotope");
        Write(dir / "unknown.json", "{\n\"bb_isotope\": \"unknown\"\n}\n");
        cfg.LoadFile((dir / "unknown.json").string());
        Reject([] { PrimaryGeneratorAction unknown; }, "unknown isotope");
        Write(dir / "valid.json", "{\n\"bb_isotope\": \"Xe136\"\n}\n");
        cfg.LoadFile((dir / "valid.json").string());
        PrimaryGeneratorAction valid;
        ++checks;
        Write(dir / "se.json", "{\n\"bb_isotope\": \"Se82\"\n}\n");
        cfg.LoadFile((dir / "se.json").string());
        PrimaryGeneratorAction se;
        ++checks;

        auto gas = GasPropertiesFactory::GetGas("Ar");
        IonizationModel first(gas, 777), second(gas, 777);
        const std::vector<double> eion{2000.0 * gas.wValue}, drift{0.0};
        const auto before = first.ComputeEventElectrons(eion, drift);
        const auto expected = second.ComputeEventElectrons(eion, drift);
        (void)Accepted(24680);
        const auto after = first.ComputeEventElectrons(eion, drift);
        const auto expectedAfter = second.ComputeEventElectrons(eion, drift);
        Check(before.primary == expected.primary && after.primary == expectedAfter.primary &&
              before.surviving == expected.surviving && after.surviving == expectedAfter.surviving,
              "G4 bb0nu draws do not advance the private ionization stream");
        std::cout << "PASS: " << checks << " checks; bb0nu replay/isolation, isotope/config boundaries\n";
    } catch (const std::exception& e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
