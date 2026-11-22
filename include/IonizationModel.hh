#pragma once
/// @file IonizationModel.hh
/// @brief Models primary ionization in a gas TPC.
///
/// Given an energy deposit, computes the number of electron-ion pairs using
/// the W-value and Fano-factor fluctuation (Gaussian smearing).
/// Optionally applies exponential electron attachment attenuation.

#include "GasProperties.hh"

#include <cstdint>
#include <vector>
#include <random>
#include <stdexcept>

struct IonizationDomainError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

/// Event-level integer allocation. primary is before attachment; surviving is after.
struct EventIonization {
    std::vector<long long> primary;
    std::vector<long long> surviving;
    long long totalPrimary = 0;
    long long totalSurviving = 0;
};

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
    /// Legacy per-step Gaussian/round/clamp diagnostic API; not used by production.
    int ComputeElectrons(double energyDeposit_eV, double driftDistance_cm) const;

    /// The declared event-Gaussian precision domain: mean >= 1000, F*mean >= 100,
    /// and mean >= 100*F (mu/sigma >= 10). Outside it no precision claim is made.
    static bool EventGaussianDomain(double mean, double fano);

    /// Generate one event total integer N, then conditionally allocate it with
    /// multinomial weights eion_eV/sum(eion_eV). Exactly one event-level Fano
    /// draw is made; attachment, when enabled, is applied once per segment.
    /// Positive totals outside EventGaussianDomain are rejected rather than
    /// silently presenting low-mean rounded Gaussian values as moment-preserving.
    /// F=0 requires an exactly integer mean; zero total Eion returns zero counts.
    /// Throws for mismatched/negative/non-finite inputs or out-of-range counts.
    EventIonization ComputeEventElectrons(
        const std::vector<double>& eion_eV,
        const std::vector<double>& driftDistance_cm) const;

private:
    GasProperties fGas;
    std::uint32_t fSeed;
    mutable std::mt19937 fRng;
    mutable std::normal_distribution<double> fNormalDist;
};
