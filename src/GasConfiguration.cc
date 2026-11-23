/// @file GasConfiguration.cc
/// @brief Gas-scoped, validated W/F overrides with explicit provenance.

#include "GasConfiguration.hh"
#include "ConfigManager.hh"

#include <cmath>
#include <iomanip>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>

namespace {
std::optional<double> ReadParameter(const ConfigManager& cfg,
                                   const std::string& key,
                                   const std::string& filename) {
    if (!cfg.HasKey(key)) return std::nullopt;
    const auto raw = cfg.GetString(key);
    const std::string error = filename + ":" + key + "='" + raw +
        "' must be finite and " + (key == "w_value_eV" ? "> 0" : ">= 0");
    double value;
    std::size_t consumed = 0;
    try {
        value = std::stod(raw, &consumed);
    } catch (const std::exception&) {
        throw std::runtime_error(error);
    }
    if (consumed != raw.size() || !std::isfinite(value) ||
        (key == "w_value_eV" ? value <= 0.0 : value < 0.0))
        throw std::runtime_error(error);
    return value;
}
} // namespace

GasProperties LoadGasConfiguration(ConfigManager& merged,
                                   const std::string& detectorFile,
                                   std::ostream& report,
                                   const std::string& gasFile,
                                   const std::string& fieldFile) {
    struct Layer {
        std::string filename;
        ConfigManager values;
    };
    Layer layers[] = {{gasFile, {}}, {fieldFile, {}}, {detectorFile, {}}};
    ConfigManager combined;
    std::string gasSource = "factory(Xe)";
    for (auto& layer : layers) {
        layer.values.LoadFile(layer.filename);
        combined.MergeFrom(layer.values);
        if (layer.values.HasKey("gas")) gasSource = layer.filename + ":gas";
    }

    auto gas = GasPropertiesFactory::GetGas(combined.GetString("gas", "Xe"));
    std::string wSource = "factory(" + gas.name + ")";
    std::string fSource = wSource;
    for (const auto& layer : layers) {
        const auto& cfg = layer.values;
        const auto binding = cfg.GetString("gas_name", cfg.GetString("gas", gas.name));
        if (cfg.HasKey("gas") && cfg.HasKey("gas_name") &&
            cfg.GetString("gas") != cfg.GetString("gas_name"))
            throw std::runtime_error(layer.filename + ": gas and gas_name disagree");
        // Validate even superseded names/values: malformed input is never a default.
        GasPropertiesFactory::GetGas(binding);
        const auto w = ReadParameter(cfg, "w_value_eV", layer.filename);
        const auto f = ReadParameter(cfg, "fano_factor", layer.filename);
        if (binding != gas.name) {
            if (w || f)
                report << "[gasTPC] Ignored W/F from " << layer.filename
                       << " (scoped gas=" << binding << ", selected=" << gas.name << ")\n";
            continue;
        }
        if (w) {
            gas.wValue = *w;
            wSource = layer.filename + ":w_value_eV";
        }
        if (f) {
            gas.fanoFactor = *f;
            fSource = layer.filename + ":fano_factor";
        }
    }
    // Commit the merged settings only after all gas inputs have passed validation.
    if (gas.wValue <= 0 || gas.fanoFactor < 0)
        throw std::runtime_error("Mixture requires explicit w_value_eV and fano_factor");
    merged = combined;
    std::ostringstream message;
    message << std::setprecision(12)
            << "[gasTPC] effective gas=" << gas.name << " source=" << gasSource
            << "; W_eV=" << gas.wValue << " source=" << wSource
            << "; F=" << gas.fanoFactor << " source=" << fSource << '\n';
    report << message.str();
    return gas;
}
