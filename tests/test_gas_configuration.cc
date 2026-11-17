// Focused, Geant4-free tests. See README.md for the g++ invocation.
#include "ConfigManager.hh"
#include "GasConfiguration.hh"
#include "IonizationModel.hh"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {
int checks = 0;
void Check(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
    ++checks;
}

template <class Function>
void Reject(Function action, const std::string& diagnostic) {
    try {
        action();
    } catch (const std::runtime_error& error) {
        Check(std::string(error.what()).find(diagnostic) != std::string::npos,
              "Wrong rejection: " + std::string(error.what()));
        return;
    }
    throw std::runtime_error("Expected rejection mentioning " + diagnostic);
}

void SameGas(const GasProperties& a, const GasProperties& b) {
    Check(a.name == b.name && a.wValue == b.wValue && a.fanoFactor == b.fanoFactor &&
          a.attachmentCoeff == b.attachmentCoeff && a.driftVelocity == b.driftVelocity &&
          a.diffusionT == b.diffusionT && a.diffusionL == b.diffusionL,
          "Gas properties changed unexpectedly for " + b.name);
}

void Write(const std::filesystem::path& file, const std::string& body) {
    std::ofstream out(file);
    out << "{\n" << body << "\n}\n";
    if (!out) throw std::runtime_error("Cannot write fixture " + file.string());
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("Usage: test_gas_configuration FIXTURE_DIR REPO_ROOT");
        const std::filesystem::path root(argv[2]), fixtures(argv[1]);
        std::filesystem::create_directories(fixtures);
        const std::string xe = "\"gas_name\": \"Xe\",\n\"w_value_eV\": 22.0,\n\"fano_factor\": 0.15";
        struct Result {
            GasProperties gas;
            std::string log;
            double field;
        };
        int caseId = 0;
        auto load = [&](const std::string& gasBody, const std::string& fieldBody,
                        const std::string& detectorBody) {
            const auto dir = fixtures / ("case-" + std::to_string(caseId++));
            std::filesystem::create_directory(dir);
            Write(dir / "gas.json", gasBody);
            Write(dir / "field.json", fieldBody);
            Write(dir / "detector.json", detectorBody);
            ConfigManager cfg;
            std::ostringstream log;
            auto gas = LoadGasConfiguration(cfg, (dir / "detector.json").string(), log,
                                           (dir / "gas.json").string(), (dir / "field.json").string());
            return Result{gas, log.str(), cfg.GetDouble("field_strength_V_per_cm", 500.)};
        };

        const auto ar = GasPropertiesFactory::GetGas("Ar");
        const auto xenon = GasPropertiesFactory::GetGas("Xe");
        Check(ar.wValue == 26.4 && ar.fanoFactor == .16, "Ar adopted defaults");
        Check(xenon.wValue == 22. && xenon.fanoFactor == .15, "Xe adopted defaults");
        ConfigManager actual;
        std::ostringstream actualLog;
        SameGas(LoadGasConfiguration(actual, (root / "config/detector.json").string(), actualLog,
                                    (root / "config/gas.json").string(),
                                    (root / "config/field.json").string()), xenon);
        Check(actualLog.str().find("config/gas.json:w_value_eV") != std::string::npos,
              "Real bundled Xe W source");
        Check(actual.GetDouble("field_strength_V_per_cm") == 500., "Real bundled field retained");
        std::cout << actualLog.str();

        const auto arDefault = load(xe, "", "\"gas\": \"Ar\"");
        SameGas(arDefault.gas, ar);
        Check(arDefault.log.find("scoped gas=Xe, selected=Ar") != std::string::npos,
              "Inapplicable bundled Xe parameters reported");
        Check(arDefault.log.find("W_eV=26.4 source=factory(Ar)") != std::string::npos,
              "Ar factory source reported");
        std::cout << arDefault.log;
        const auto overridden = load(xe, "", "\"gas\": \"Ar\",\n\"w_value_eV\": 28,\n\"fano_factor\": 0.2");
        Check(overridden.gas.wValue == 28. && overridden.gas.fanoFactor == .2,
              "Explicit Ar W/F must override despite bundled gas_name=Xe");
        Check(overridden.log.find("detector.json:w_value_eV") != std::string::npos &&
              overridden.log.find("detector.json:fano_factor") != std::string::npos,
              "Explicit sources reported per parameter");
        Check(std::abs(IonizationModel(overridden.gas, 12345).MeanIonPairs(28000.) - 1000.) < 1e-12,
              "Resolved W actually reaches IonizationModel");
        std::cout << overridden.log;

        const auto layered = load(xe, "\"w_value_eV\": 29,\n\"fano_factor\": 0.25,\n\"field_strength_V_per_cm\": 200",
                                  "\"gas\": \"Ar\",\n\"w_value_eV\": 30,\n\"field_strength_V_per_cm\": 450");
        Check(layered.gas.wValue == 30. && layered.gas.fanoFactor == .25 && layered.field == 450.,
              "Per-key gas -> field -> detector precedence");
        Check(layered.log.find("field.json:fano_factor") != std::string::npos,
              "Partially overridden field-layer F source");
        SameGas(load(xe, "\"gas_name\": \"Xe\",\n\"w_value_eV\": 23", "\"gas\": \"Ar\"").gas, ar);
        const auto partial = load(xe, "", "\"gas\": \"Ar\",\n\"w_value_eV\": \"27.5\"");
        Check(partial.gas.wValue == 27.5 && partial.gas.fanoFactor == .16,
              "Partial override and legacy numeric-string compatibility");
        const auto zero = load(xe, "", "\"gas\": \"Ar\",\n\"fano_factor\": 0");
        Check(zero.gas.fanoFactor == 0. && zero.gas.wValue == 26.4, "F=0 is legal");
        Check(load(xe, "", "\"fano_factor\": 1.2").gas.fanoFactor == 1.2,
              "Existing Gaussian model permits finite super-Poisson F");
        const auto legacy = load(xe, "", "\"gas\": \"Xe\",\n\"w_value_eV\": 21.9,\n\"fano_factor\": 0.17");
        Check(legacy.gas.wValue == 21.9 && legacy.gas.fanoFactor == .17,
              "Intentional legacy Xe override remains possible");

        const GasProperties otherGases[] = {
            {"SF6", 34., .57, .05, .1, .030, .025},
            {"SeF6", 33., .55, .03, .2, .028, .022}
        };
        for (const auto& expected : otherGases) {
            SameGas(GasPropertiesFactory::GetGas(expected.name), expected);
            SameGas(load(xe, "", "\"gas\": \"" + expected.name + "\"").gas, expected);
        }
        // Also pin the pre-existing non-W/F Ar/Xe properties: S2a must not tune transport.
        Check(ar.attachmentCoeff == 0. && ar.driftVelocity == 1.6 &&
              ar.diffusionT == .010 && ar.diffusionL == .010, "Ar legacy non-W/F values");
        Check(xenon.attachmentCoeff == 0. && xenon.driftVelocity == 2. &&
              xenon.diffusionT == .013 && xenon.diffusionL == .012, "Xe legacy non-W/F values");

        for (const auto& bad : {"0", "-1", "nan", "inf", "-inf", "1e309", "1.2junk",
                                "null", "true", "\"oops\"", "\"\"", ""})
            Reject([&] { load(xe, "", "\"gas\": \"Ar\",\n\"w_value_eV\": " + std::string(bad)); },
                   "w_value_eV");
        for (const auto& bad : {"-0.01", "nan", "inf", "1e309", "0.2junk", "null", "\"\"", ""})
            Reject([&] { load(xe, "", "\"fano_factor\": " + std::string(bad)); }, "fano_factor");
        Reject([&] { load("\"gas_name\": \"Xe\",\n\"w_value_eV\": 0", "",
                           "\"gas\": \"Ar\",\n\"w_value_eV\": 28"); }, "w_value_eV");
        Reject([&] { load(xe, "\"fano_factor\": -1", "\"fano_factor\": 0.2"); }, "fano_factor");
        Reject([&] { load(xe, "", "\"gas\": \"unknown\""); }, "unknown gas");
        Reject([&] { load("\"gas_name\": \"unknown\"", "", "\"gas\": \"Ar\""); }, "unknown gas");
        Reject([&] { load(xe, "", "\"gas\": \"Ar\",\n\"gas_name\": \"Xe\""); }, "disagree");
        Reject([&] { GasPropertiesFactory::GetGas("unknown"); }, "unknown gas");

        std::cout << "PASS: " << checks << " checks; adopted/legacy defaults, effective W, "
                     "layered sources, gas scoping, partial overrides, invalid-value rejection\n";
    } catch (const std::exception& error) {
        std::cerr << "FAIL: " << error.what() << '\n';
        return 1;
    }
}
