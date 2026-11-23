/// @file GasProperties.cc
/// @brief Pre-set gas parameters for Ar, Xe, SF6, and SeF6.

#include "GasProperties.hh"

GasProperties GasPropertiesFactory::GetGas(const std::string& name) {
    // -----------------------------------------------------------------------
    // Ar/Xe gas-phase W/F baseline adopted in the energy-resolution study.
    // Source and scope: studies/energy_resolution/references/transport.md, section 4.
    // -----------------------------------------------------------------------
    // Mixture W/F must be supplied explicitly by the run configuration.
    if (name == "NeCO2_90_10" || name == "ArCO2_90_10" || name == "XeCO2_90_10")
        return {name, 0., -1., 0., 0., 0., 0.};
    if (name == "Ne") {
        // Ideal alpha ionization; drift is applied offline with Magboltz.
        return {"Ne", 36.6, 0.17, 0.0, 0.0, 0.0, 0.0};
    }
    if (name == "Ar") {
        return {
            "Ar",
            26.4,   // wValue        [eV]
            0.16,   // fanoFactor
            0.0,    // attachmentCoeff [1/cm]
            1.6,    // driftVelocity  [cm/µs]  order-of-magnitude, not used here
            0.010,  // diffusionT     [cm/√cm]
            0.010   // diffusionL     [cm/√cm]
        };
    }

    // -----------------------------------------------------------------------
    // Xenon (non-attaching noble gas, excellent for TPCs)
    // Same adopted gas-phase reference as Ar; other properties remain legacy.
    // -----------------------------------------------------------------------
    if (name == "Xe") {
        return {
            "Xe",
            22.0,   // wValue        [eV]
            0.15,   // fanoFactor
            0.0,    // attachmentCoeff [1/cm]  – noble gas, no attachment
            2.0,    // driftVelocity  [cm/µs]  at ~500 V/cm
            0.013,  // diffusionT     [cm/√cm]
            0.012   // diffusionL     [cm/√cm]
        };
    }

    // -----------------------------------------------------------------------
    // SF6 – strong electron-attaching gas (negative-ion TPC candidate)
    // W = 34.0 eV, Fano = 0.57  [Christophorou et al.]
    // High attachment coeff → electrons captured quickly
    // -----------------------------------------------------------------------
    if (name == "SF6") {
        return {
            "SF6",
            34.0,   // wValue        [eV]
            0.57,   // fanoFactor
            0.05,   // attachmentCoeff [1/cm]
            0.1,    // driftVelocity  [cm/µs]
            0.030,  // diffusionT
            0.025   // diffusionL
        };
    }

    // -----------------------------------------------------------------------
    // SeF6 – selenium hexafluoride (experimental negative-ion TPC gas)
    // Parameters estimated from analogy with SF6 and literature
    // -----------------------------------------------------------------------
    if (name == "Se82F6") {
        // NvDEx design W/F and one collected negative charge per ion pair.
        // Drift and diffusion for this study are applied offline.
        return {"Se82F6", 32.0, 0.19, 0.0, 0.0, 0.0, 0.0};
    }
    if (name == "SeF6") {
        return {
            "SeF6",
            33.0,   // wValue        [eV]
            0.55,   // fanoFactor
            0.03,   // attachmentCoeff [1/cm]
            0.2,    // driftVelocity  [cm/µs]
            0.028,  // diffusionT
            0.022   // diffusionL
        };
    }

    throw std::runtime_error("GasPropertiesFactory: unknown gas '" + name + "'");
}
