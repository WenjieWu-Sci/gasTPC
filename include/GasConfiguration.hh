#pragma once
/// @file GasConfiguration.hh
/// @brief Resolve gas-specific W/F before constructing the ionization model.

#include "GasProperties.hh"

#include <iosfwd>
#include <string>

class ConfigManager;

/// Merge gas -> field -> detector, then apply W/F layers scoped to the selected
/// `gas`. `gas_name` binds properties within its file; it is not a gas selector.
/// Throws on unknown gases, conflicting same-file names or invalid W/F, including
/// invalid values in overridden/inapplicable layers. Reports effective sources.
/// Other gas properties retain their factory values. No Geant4 dependency.
GasProperties LoadGasConfiguration(
    ConfigManager& merged, const std::string& detectorFile, std::ostream& report,
    const std::string& gasFile = "config/gas.json",
    const std::string& fieldFile = "config/field.json");
