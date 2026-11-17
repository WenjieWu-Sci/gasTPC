#pragma once
/// @file ConfigManager.hh
/// @brief Flat JSON config storage with a process-wide default instance.
///
/// Implements a simple hand-rolled parser that handles:
///   - String values  (quoted)
///   - Numeric values (integer / floating-point)
///   - Boolean values (true / false)
/// No external JSON library is required.

#include <map>
#include <stdexcept>
#include <string>

class ConfigManager {
public:
    /// Independent instances allow validation of individual configuration layers.
    ConfigManager() = default;
    /// Return the single global instance.
    static ConfigManager& Instance();

    /// Merge a parsed layer; its keys override existing keys.
    void MergeFrom(const ConfigManager& other);

    /// Load (or merge) a JSON file into the internal map.
    /// Missing or unreadable files emit a note and leave existing settings intact.
    void LoadFile(const std::string& filename);

    std::string GetString(const std::string& key, const std::string& def = "") const;
    double      GetDouble(const std::string& key, double def = 0.0) const;
    int         GetInt   (const std::string& key, int    def = 0)   const;
    bool        GetBool  (const std::string& key, bool   def = false) const;
    bool        HasKey   (const std::string& key) const;

private:
    std::map<std::string, std::string> fConfig;
};
