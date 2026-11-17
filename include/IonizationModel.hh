#pragma once
/// @file IonizationModel.hh
/// @brief Models primary ionization in a gas TPC.
///
/// Given an energy deposit, computes the number of electron-ion pairs using
/// the W-value and Fano-factor fluctuation (Gaussian smearing).
/// Optionally applies exponential electron attachment attenuation.

#include "GasProperties.hh"

#include <cstdint>
#include <random>

class IonizationModel {
public:
    /// Seed controls this model's private mt19937, not the Geant4 engine.
    IonizationModel(const GasProperties& gas, std::uint32_t seed);

    /// Initial seed identity; draws continue for the lifetime of this instance.
    std::uint32_t GetSeed() const { return fSeed; }

    /// Returns the mean number of ion pairs without fluctuations.
    double MeanIonPairs(double energyDeposit_eV) const;

    /// Returns the number of surviving electrons after ionization fluctuations
    /// and electron attachment over @p driftDistance_cm.
    int ComputeElectrons(double energyDeposit_eV, double driftDistance_cm) const;

private:
    GasProperties fGas;
    std::uint32_t fSeed;
    mutable std::mt19937 fRng;
    mutable std::normal_distribution<double> fNormalDist;
};
