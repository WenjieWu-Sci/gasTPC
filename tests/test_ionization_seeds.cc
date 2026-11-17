// Pure C++ seed/sequence checks, not a Fano-statistics validation.
#include "ConfigManager.hh"
#include "IonizationModel.hh"
#include "RandomSeeds.hh"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}
template <class Function>
void Reject(Function action, const std::string& key) {
    try {
        action();
    } catch (const std::runtime_error& error) {
        Check(std::string(error.what()).find(key) != std::string::npos, error.what());
        return;
    }
    throw std::runtime_error("Expected invalid seed rejection: " + key);
}
std::vector<int> Sequence(const GasProperties& gas, std::uint32_t seed) {
    IonizationModel model(gas, seed);
    Check(model.GetSeed() == seed, "Model must store/use the exact uint32 seed");
    std::vector<int> result;
    for (int i = 0; i < 64; ++i)
        result.push_back(model.ComputeElectrons(34000., 2.));
    return result;
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 2) throw std::runtime_error("Usage: test_ionization_seeds FIXTURE_DIR");
        const std::filesystem::path dir(argv[1]);
        std::filesystem::create_directories(dir);
        int caseId = 0;
        auto config = [&](const std::string& body) {
            const auto file = dir / ("seed-" + std::to_string(caseId++) + ".json");
            {
                std::ofstream out(file);
                out << "{\n" << body << "\n}\n";
                if (!out) throw std::runtime_error("Cannot write seed fixture");
            }
            ConfigManager cfg;
            cfg.LoadFile(file.string());
            return cfg;
        };
        // Known vectors for one SplitMix64 step, low 32 bits (not std::hash).
        Check(DeriveIonizationSeed(0) == UINT32_C(2065550767), "SplitMix64 vector 0");
        Check(DeriveIonizationSeed(1) == UINT32_C(2298633409), "SplitMix64 vector 1");
        Check(DeriveIonizationSeed(42) == UINT32_C(803958421), "SplitMix64 vector 42");
        Check(DeriveIonizationSeed(12345) == UINT32_C(2849051040), "SplitMix64 vector 12345");
        const auto defaults = ResolveRandomSeeds(ConfigManager{});
        Check(defaults.root == 12345 && defaults.ionization == UINT32_C(2849051040) &&
              !defaults.ionizationExplicit, "Default root/derived ionization");
        const auto derived = ResolveRandomSeeds(config("\"random_seed\": 42"));
        Check(derived.root == 42 && derived.ionization == UINT32_C(803958421) &&
              !derived.ionizationExplicit, "Explicit root must change derived seed");
        const auto explicitSeeds = ResolveRandomSeeds(config("\"random_seed\": 42,\n\"ionization_seed\": 17"));
        Check(explicitSeeds.root == 42 && explicitSeeds.ionization == 17 &&
              explicitSeeds.ionizationExplicit, "Independent explicit ionization seed");
        const auto onlyIon = ResolveRandomSeeds(config("\"ionization_seed\": 0"));
        Check(onlyIon.root == 12345 && onlyIon.ionization == 0 && onlyIon.ionizationExplicit,
              "Explicit ionization=0 is legal without changing default root");
        const auto boundaries = ResolveRandomSeeds(config("\"random_seed\": \"2147483647\",\n\"ionization_seed\": \"4294967295\""));
        Check(boundaries.root == UINT32_C(2147483647) && boundaries.ionization == UINT32_MAX,
              "Exact upper bounds and numeric-string compatibility");
        Check(ResolveRandomSeeds(config("\"random_seed\": 1")).root == 1, "Minimum root");
        Check(ResolveRandomSeeds(config("\"random_seed\": 20261115")).root == 20261115,
              "Existing study random_seed unchanged");
        auto layered = config("\"random_seed\": 13,\n\"ionization_seed\": 9");
        layered.MergeFrom(config("\"random_seed\": 42"));
        const auto layeredSeeds = ResolveRandomSeeds(layered);
        Check(layeredSeeds.root == 42 && layeredSeeds.ionization == 9, "Merged per-key priority");

        for (const auto& bad : {"0", "-1", "+1", "1.0", "1e3", "nan", "inf", "true", "null",
                                "2147483648", "4294967296", "9007199254740993",
                                "18446744073709551616", "\"\"", "\" 42\"", "\"42 \"", "42junk", ""})
            Reject([&] { ResolveRandomSeeds(config("\"random_seed\": " + std::string(bad))); }, "random_seed");
        for (const auto& bad : {"-1", "+1", "1.5", "1e3", "nan", "inf", "false", "null",
                                "4294967296", "9007199254740993", "18446744073709551616",
                                "\"\"", "\" 17\"", "\"17 \"", "17junk", ""})
            Reject([&] { ResolveRandomSeeds(config("\"ionization_seed\": " + std::string(bad))); }, "ionization_seed");

        const auto gas = GasPropertiesFactory::GetGas("SF6"); // Exercises Fano AND attachment.
        const auto first = Sequence(gas, defaults.ionization);
        Check(first == Sequence(gas, defaults.ionization), "Reconstructing a model repeats sequence");
        Check(first != Sequence(gas, derived.ionization), "Different roots yield nonidentical sequences");
        Check(std::set<int>(first.begin(), first.end()).size() > 1, "Sequence is nondegenerate");
        Check(Sequence(gas, explicitSeeds.ionization) == Sequence(gas, 17),
              "Explicit resolved seed actually controls the model");
        Check(Sequence(gas, boundaries.ionization) != Sequence(gas, onlyIon.ionization),
              "uint32 max is not truncated to zero");
        IonizationModel a(gas, 77), b(gas, 77);
        std::mt19937 unrelated(99);
        for (int i = 0; i < 32; ++i) {
            unrelated();
            Check(a.ComputeElectrons(34000., 2.) == b.ComputeElectrons(34000., 2.),
                  "Other random engines cannot advance the private ionization stream");
        }
        a.ComputeElectrons(34000., 2.); // Odd normal draw count also covers a cached variate.
        auto copied = a; // Preserve normal-distribution cache and attachment RNG state.
        for (int i = 0; i < 16; ++i)
            Check(a.ComputeElectrons(34000., 2.) == copied.ComputeElectrons(34000., 2.),
                  "Existing model-by-value semantics retain RNG state");
        auto noFluctuations = gas;
        noFluctuations.fanoFactor = 0.;
        noFluctuations.attachmentCoeff = 0.;
        IonizationModel exact(noFluctuations, 1);
        Check(exact.MeanIonPairs(34000.) == 1000., "Mean interface and energy unit unchanged");
        Check(exact.ComputeElectrons(34000., 100.) == 1000, "F=0/no attachment semantics unchanged");
        Check(exact.ComputeElectrons(0., 2.) == 0 && exact.ComputeElectrons(-1., 2.) == 0,
              "Nonpositive deposit semantics unchanged");
        noFluctuations.attachmentCoeff = .05;
        IonizationModel attached(noFluctuations, 1);
        Check(attached.ComputeElectrons(34000., 0.) == 1000, "Zero drift has no attachment");
        Check(attached.ComputeElectrons(34000., 1.e6) == 0, "Long drift attachment still applied");
        std::cout << "effective root/Geant4=" << defaults.root << " ionization=" << defaults.ionization
                  << " engine=std::mt19937 rule=" << kIonizationSeedDerivation << '\n';
        std::cout << "effective root/Geant4=" << explicitSeeds.root << " ionization=" << explicitSeeds.ionization
                  << " engine=std::mt19937 rule=explicit:ionization_seed\n";
        std::cout << "PASS: " << checks << " checks; parsing/ranges, derivation, independent "
                     "reconstructed streams, unchanged ionization/attachment interfaces\n";
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}
